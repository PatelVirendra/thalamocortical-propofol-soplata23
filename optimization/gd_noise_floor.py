"""
GD noise-floor / loss-landscape diagnostic for the Jaxley GD optimizer.

Measures, at a base parameter point (default: published defaults):
  1. Determinism: the loss at the identical point evaluated twice (separate calls).
  2. 1-D roughness: loss at base +/- delta (log10) for each free parameter, for several deltas.
  3. (optional, --with-grad) Autodiff gradient d(loss)/d(log10 g) with the GD graph, compared
     against central finite differences at each delta.

Forward evaluations reuse the exact sim_loss_fn used by optimize_jaxley_gd.py (same stimulus seed,
same windows, same loss). Forward-only evaluation stores no AD residuals, so VRAM is small;
--vmap-batch controls how many points are simulated in parallel (default 1 = safest on 6 GB).

Results are appended to a JSON file after every batch, so an interrupted run can be resumed
with the same command.

Example (GPU, full network):
  python gd_noise_floor.py --gpu --params 0 1 --deltas 1e-4 1e-3 1e-2 1e-1
  python gd_noise_floor.py --gpu --with-grad --tbptt-chunks 20
"""
import os
import sys

os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"

import json
import time
import argparse

import numpy as np
import jax

jax.config.update("jax_enable_x64", False)
import jax.numpy as jnp

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
import optimize_jaxley_gd as gd
from optimization_targets import PARAM_NAMES, PARAM_BOUNDS, PARAM_DEFAULTS, FREE_PARAMS

DTYPE = jnp.float32


def main():
    ap = argparse.ArgumentParser(description="Noise floor / landscape roughness for Jaxley GD loss.")
    ap.add_argument('--params', type=int, nargs='+', default=list(FREE_PARAMS), help="Free param indices to scan")
    ap.add_argument('--deltas', type=float, nargs='+', default=[1e-4, 1e-3, 1e-2, 1e-1], help="log10 offsets")
    ap.add_argument('--base', type=float, nargs='+', default=None, help="Base log10 params (10 values); default = PARAM_DEFAULTS")
    ap.add_argument('--base-from-history', type=str, default=None, help="Use best_params_log10 of last entry in a history_gd.pkl")
    ap.add_argument('--seed', type=int, default=64)
    ap.add_argument('--duration', type=float, default=30000.0)
    ap.add_argument('--sigma', type=float, default=0.10)
    ap.add_argument('--small', action='store_true')
    ap.add_argument('--gpu', action='store_true')
    ap.add_argument('--vmap-batch', type=int, default=1, help="Points simulated in parallel (forward only)")
    ap.add_argument('--with-grad', action='store_true', help="Also compute the autodiff gradient at the base point")
    ap.add_argument('--tbptt-chunks', type=int, default=20, help="TBPTT horizon for --with-grad (5 ms chunks)")
    ap.add_argument('--output', type=str, default=None, help="Output JSON (default: gd_noise_floor.json next to this script)")
    args, _ = ap.parse_known_args()

    jax.config.update("jax_platform_name", "gpu" if args.gpu else "cpu")
    duration_ms = 5000.0 if args.small else args.duration
    out_path = args.output or os.path.join(os.path.dirname(os.path.abspath(__file__)), "gd_noise_floor.json")

    # ---- base point ----
    if args.base_from_history:
        import pickle
        with open(args.base_from_history, 'rb') as f:
            hist = pickle.load(f)
        base = np.array(hist[-1]['best_params_log10'], dtype=np.float64)
    elif args.base is not None:
        assert len(args.base) == len(PARAM_NAMES), "--base needs 10 values"
        base = np.array(args.base, dtype=np.float64)
    else:
        base = PARAM_DEFAULTS.astype(np.float64).copy()

    # ---- resume ----
    results = {'config': {'seed': args.seed, 'duration_ms': duration_ms, 'sigma': args.sigma, 'small': args.small,
                          'base_log10': base.tolist(), 'tbptt_chunks': args.tbptt_chunks,
                          'vmap_batch': args.vmap_batch},
               'evals': []}
    if os.path.exists(out_path):
        with open(out_path) as f:
            prev = json.load(f)
        if prev.get('config', {}).get('base_log10') == results['config']['base_log10'] and \
           prev['config'].get('seed') == args.seed and prev['config'].get('duration_ms') == duration_ms:
            results = prev
            print(f"Resuming from {out_path} ({len(results['evals'])} evaluations done).")
    done = {e['tag'] for e in results['evals']}

    def save():
        with open(out_path, 'w') as f:
            json.dump(results, f, indent=2)

    # ---- points to evaluate: (tag, param_idx, delta, log10 vector) ----
    points = [('base_a', -1, 0.0, base.copy())]
    for p in args.params:
        lo, hi = PARAM_BOUNDS[p]
        for d in args.deltas:
            for sgn in (+1, -1):
                x = base.copy()
                x[p] = x[p] + sgn * d
                if not (lo < x[p] < hi):
                    print(f"  skip {PARAM_NAMES[p]} {sgn*d:+g}: outside bounds")
                    continue
                points.append((f"p{p}_{sgn*d:+g}", p, sgn * d, x))
    points.append(('base_b', -1, 0.0, base.copy()))  # evaluated last, in a separate call
    todo = [pt for pt in points if pt[0] not in done]

    # ---- environment ----
    env = gd.build_simulation_env(duration_ms=duration_ms, is_small=args.small, seed=args.seed)
    sim_loss_fn = gd.build_differentiable_sim_loss_fn(env, sigma=args.sigma, tbptt_chunks=args.tbptt_chunks)
    stim = gd.pregenerate_stimulus_single_seed(
        duration_ms, env['dt'], len(env['py_soma_cols']), len(env['in_soma_cols']),
        len(env['tc_soma_cols']), len(env['re_soma_cols']), True, args.seed,
        env['params_dict'], env['py_dend_area'], env['tc_area_cm2'], env['re_area_cm2'])
    low = jnp.array(PARAM_BOUNDS[:, 0], dtype=DTYPE)
    high = jnp.array(PARAM_BOUNDS[:, 1], dtype=DTYPE)

    def loss_of_log10(x):
        return sim_loss_fn(gd.inverse_transform(x, low, high), stim)

    fwd_batch = jax.jit(jax.vmap(loss_of_log10))
    keep = ['total_loss', 'max_v', 'r_py_I', 'r_in_I', 'r_tc_I', 'r_re_I', 'r_py_C', 'r_in_C', 'r_tc_C', 'r_re_C',
            'rms_slow_I', 'rms_slow_C', 'fast_slow_I', 'fast_slow_C', 'slow_I_slow_C', 'c_fraction']

    # base_b must be its own call (true repeat), so run it after everything else
    # base_a and base_b are each run alone (batch of 1, same compiled program) so their difference
    # measures true run-to-run nondeterminism, not float rounding from a different vmap batch shape.
    head_todo = [pt for pt in todo if pt[0] == 'base_a']
    main_todo = [pt for pt in todo if pt[0] not in ('base_a', 'base_b')]
    tail_todo = [pt for pt in todo if pt[0] == 'base_b']
    bs = max(1, args.vmap_batch)
    groups = [[pt] for pt in head_todo] + [main_todo[i:i + bs] for i in range(0, len(main_todo), bs)] + [[pt] for pt in tail_todo]
    for group in groups:
        X = jnp.array(np.stack([pt[3] for pt in group]), dtype=DTYPE)
        t0 = time.time()
        losses, infos = fwd_batch(X)
        losses.block_until_ready()
        dt_s = time.time() - t0
        for k, (tag, p, d, x) in enumerate(group):
            rec = {'tag': tag, 'param': int(p), 'delta': float(d), 'loss': float(losses[k]),
                   'info': {kk: float(infos[kk][k]) for kk in keep if kk in infos}, 'seconds': dt_s / len(group)}
            results['evals'].append(rec)
            print(f"  {tag:<16} loss={rec['loss']:10.4f}  ({dt_s:.1f}s batch)")
        save()

    # ---- optional autodiff gradient at base ----
    if args.with_grad and 'grad_log10' not in results:
        print(f"Computing autodiff gradient at base (TBPTT {args.tbptt_chunks} chunks); compile may take ~15 min...")
        g_fn = jax.jit(jax.value_and_grad(lambda x: loss_of_log10(x)[0]))
        t0 = time.time()
        val, g = g_fn(jnp.array(base, dtype=DTYPE))
        g.block_until_ready()
        results['grad_log10'] = [float(v) for v in np.array(g)]
        results['grad_loss'] = float(val)
        results['grad_seconds'] = time.time() - t0
        save()

    report(results)
    print(f"\nSaved: {out_path}")


def report(results):
    ev = {e['tag']: e for e in results['evals']}
    print("\n" + "=" * 92)
    print("GD NOISE FLOOR REPORT")
    print("=" * 92)
    la, lb = ev.get('base_a', {}).get('loss'), ev.get('base_b', {}).get('loss')
    if la is not None and lb is not None:
        print(f"Determinism: base_a={la:.6f}  base_b={lb:.6f}  |diff|={abs(la - lb):.3e}"
              + ("  -> DETERMINISTIC" if la == lb else "  -> NON-DETERMINISTIC (GPU reductions?)"))
    if results['config'].get('vmap_batch', 1) > 1:
        print("Note: scan points ran with vmap batch > 1; a different batch shape compiles a different program, and its\n      float32 rounding differences alone are amplified by chaos. Compare them against base_a with care.")
    if la is None:
        return
    grad = results.get('grad_log10')
    print(f"\n{'Param':<15} {'delta':>8} {'L(+d)':>10} {'L(-d)':>10} {'|dL|max':>9} {'FD slope':>11} {'AD grad':>11}")
    print("-" * 92)
    params = sorted({e['param'] for e in results['evals'] if e['param'] >= 0})
    for p in params:
        deltas = sorted({abs(e['delta']) for e in results['evals'] if e['param'] == p})
        for d in deltas:
            lp = ev.get(f"p{p}_{d:+g}", {}).get('loss')
            lm = ev.get(f"p{p}_{-d:+g}", {}).get('loss')
            dmax = max(abs(v - la) for v in (lp, lm) if v is not None) if (lp is not None or lm is not None) else float('nan')
            fd = (lp - lm) / (2 * d) if (lp is not None and lm is not None) else float('nan')
            ad = f"{grad[p]:11.3e}" if grad is not None else f"{'-':>11}"
            fmt = lambda v: f"{v:10.3f}" if v is not None else f"{'-':>10}"
            print(f"{PARAM_NAMES[p]:<15} {d:8.0e} {fmt(lp)} {fmt(lm)} {dmax:9.3f} {fd:11.3e} {ad}")
    print("\nReading: if |dL| at delta=1e-4..1e-3 is comparable to |dL| at 1e-1, the loss is rough at the")
    print("GD step scale (Adam moves ~0.5*LR in log10 per step) and FD slopes will not agree with AD grads.")
    print("Use the spread of |dL| at the smallest delta to set --rollback-factor above the noise floor.")


if __name__ == '__main__':
    main()
