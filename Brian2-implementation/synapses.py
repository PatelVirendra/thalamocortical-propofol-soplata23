"""
synapses.py — Brian2 Synaptic Connections
"""

import numpy as np
import brian2 as b2
import config
from netcon import netcon_nearest_neighbors
from utils import get_independent_draws

def _replace_voltage_refs(eqns, pre_var=None, post_var=None):
    """Replace v_post/v_pre with compartment-specific voltages."""
    if post_var:
        eqns = eqns.replace('v_post', f'{post_var}_post')
    if pre_var:
        eqns = eqns.replace('v_pre', f'{pre_var}_pre')
    return eqns

# =============================================================================
# SHARED SYNAPSE EQUATION TEMPLATES 
# =============================================================================

_AMPA_STP_EQNS = '''
normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool)))
                          / (Npost / Npre), 0, Npre)             : 1
iAMPA_post = -(gAMPA / normalizing_factor) * res_AMPA * sAMPA
             * (v_post - EAMPA)                                  : amp/meter**2 (summed)
dsAMPA/dt  = alpha_AMPA / (1 + exp(-(v_pre - 20*mV) / (2*mV)))
             - sAMPA / tauAMPA                                   : 1 (clock-driven)
dres_AMPA/dt = (1 - res_AMPA) / tauRes_AMPA                      : 1 (clock-driven)
Npre           : 1
Npost          : 1
alpha_AMPA     : 1/second
tauAMPA        : second
deprFactor     : 1
tauRes_AMPA    : second
gAMPA          : siemens/meter**2
EAMPA          : volt
radius         : 1
remove_recurrent_bool : boolean
'''

_NMDA_STP_EQNS = '''
normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool)))
                          / (Npost / Npre), 0, Npre)             : 1
iNMDA_post = -(gNMDA / normalizing_factor) * res_NMDA * sNMDA
             * (v_post - ENMDA)                                  : amp/meter**2 (summed)
dsNMDA/dt  = alphaS_NMDA * xNMDA * (1 - sNMDA) - sNMDA / tauS_NMDA : 1 (clock-driven)
dxNMDA/dt  = alphaX_NMDA / (1 + exp(-(v_pre - 20*mV) / (2*mV)))
             - xNMDA / tauX_NMDA                                 : 1 (clock-driven)
dres_NMDA/dt = (1 - res_NMDA) / tauRes_NMDA                      : 1 (clock-driven)
Npre           : 1
Npost          : 1
alphaS_NMDA    : 1/second
tauS_NMDA      : second
alphaX_NMDA    : 1/second
tauX_NMDA      : second
deprFactor     : 1
tauRes_NMDA    : second
gNMDA          : siemens/meter**2
ENMDA          : volt
radius         : 1
remove_recurrent_bool : boolean
'''

_GABAA_STP_EQNS = '''
normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool)))
                          / (Npost / Npre), 0, Npre)             : 1
iGABAA_post = -propoCondMult * gGABAA / normalizing_factor
              * res_GABAA * sGABAA * (v_post - EGABAA)           : amp/meter**2 (summed)
dsGABAA/dt  = alpha_GABAA / (1 + exp(-(v_pre - 20*mV) / (2*mV)))
              - sGABAA / (tauGABAA * propoTauMult)               : 1 (clock-driven)
dres_GABAA/dt = (1 - res_GABAA) / tauRes_GABAA                   : 1 (clock-driven)
Npre           : 1
Npost          : 1
alpha_GABAA    : 1/second
tauGABAA       : second
deprFactor     : 1
tauRes_GABAA   : second
gGABAA         : siemens/meter**2
EGABAA         : volt
radius         : 1
remove_recurrent_bool : boolean
propoCondMult  : 1
propoTauMult   : 1
'''

def _make_synapse(source, target, template_name, params, random_seed_type_id, 
                  synapse_name,
                  is_ampa=True, extra_eqs='', p_connect=None, delay=0.1*b2.ms,
                  pre_var='v_soma', post_var='v_soma', debug=False):
    # Logic to map templates
    if template_name == 'AMPA':
        eqns = _replace_voltage_refs(_AMPA_STP_EQNS, pre_var, post_var)
        eqns = eqns.replace('iAMPA_post', f'i{synapse_name}_post')
        on_pre = 'res_AMPA = deprFactor * res_AMPA'
    elif template_name == 'NMDA':
        eqns = _replace_voltage_refs(_NMDA_STP_EQNS, pre_var, post_var)
        eqns = eqns.replace('iNMDA_post', f'i{synapse_name}_post')
        on_pre = 'res_NMDA = deprFactor * res_NMDA'
    else:
        eqns = _replace_voltage_refs(_GABAA_STP_EQNS, pre_var, post_var)
        eqns = eqns.replace('iGABAA_post', f'i{synapse_name}_post')
        on_pre = 'res_GABAA = deprFactor * res_GABAA'
    
    syn = b2.Synapses(source, target, model=eqns, on_pre=on_pre, delay=config.transmission_delay, method='euler', name=synapse_name)
    return syn

def _nn_connect(syn, n_pre, n_post, n_neighbors, remove_recurrent):
    mat = netcon_nearest_neighbors(n_neighbors * 2, n_pre, n_post, remove_recurrent)
    src, tgt = mat.nonzero()
    syn.connect(i=src, j=tgt)
    return src, tgt

def _all_to_all_connect(syn):
    syn.connect()

# =============================================================================
# INTRACORTICAL SYNAPSES
# =============================================================================

def make_IAMPA_PYso_PYdr(PYso_group, PYdr_group, params, n_neighbors=10, remove_recurrent=True):
    syn = _make_synapse(PYso_group, PYdr_group, 'AMPA', params, 7, 'AMPA_PYso_PYdr', pre_var='v_soma', post_var='v_dend')
    src, _ = _nn_connect(syn, config.Npy, config.Npy, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.alpha_AMPA, syn.tauAMPA = params['gAMPA_PYso_PYdr'] * b2.siemens / b2.cm**2, 0 * b2.mV, 3.48 / b2.ms, 2 * b2.ms
    syn.deprFactor, syn.tauRes_AMPA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    
    draws = get_independent_draws(np.arange(len(src)), type_id=7, global_seed=config.randSeed, num_draws=2)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    syn.res_AMPA = 0.8 - 0.1 * draws[1]
    return syn

def make_INMDA_PYso_PYdr(PYso_group, PYdr_group, params, n_neighbors=10, remove_recurrent=True):
    syn = _make_synapse(PYso_group, PYdr_group, 'NMDA', params, 8, 'NMDA_PYso_PYdr', pre_var='v_soma', post_var='v_dend')
    src, _ = _nn_connect(syn, config.Npy, config.Npy, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gNMDA, syn.ENMDA, syn.alphaS_NMDA, syn.tauS_NMDA, syn.alphaX_NMDA, syn.tauX_NMDA = params['gNMDA_PYso_PYdr'] * b2.siemens / b2.cm**2, 0 * b2.mV, 0.5 / b2.ms, 100 * b2.ms, 3.48 / b2.ms, 2 * b2.ms
    syn.deprFactor, syn.tauRes_NMDA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    
    draws = get_independent_draws(np.arange(len(src)), type_id=8, global_seed=config.randSeed, num_draws=3)
    syn.sNMDA = 0.0 + 0.1 * draws[0]
    syn.xNMDA = 0.0 + 0.1 * draws[1]
    syn.res_NMDA = 0.8 - 0.1 * draws[2]
    return syn

def make_IAMPA_PYso_IN(PYso_group, IN_group, params, n_neighbors=10, remove_recurrent=False):
    syn = _make_synapse(PYso_group, IN_group, 'AMPA', params, 9, 'AMPA_PYso_IN', pre_var='v_soma', post_var='v')
    src, _ = _nn_connect(syn, config.Npy, config.Ninh, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.alpha_AMPA, syn.tauAMPA = params['gAMPA_PYso_IN'] * b2.siemens / b2.cm**2, 0 * b2.mV, 3.48 / b2.ms, 2 * b2.ms
    syn.deprFactor, syn.tauRes_AMPA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    
    draws = get_independent_draws(np.arange(len(src)), type_id=9, global_seed=config.randSeed, num_draws=2)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    syn.res_AMPA = 0.8 - 0.1 * draws[1]
    return syn

def make_INMDA_PYso_IN(PYso_group, IN_group, params, n_neighbors=10, remove_recurrent=False):
    syn = _make_synapse(PYso_group, IN_group, 'NMDA', params, 10, 'NMDA_PYso_IN', pre_var='v_soma', post_var='v')
    src, _ = _nn_connect(syn, config.Npy, config.Ninh, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gNMDA, syn.ENMDA, syn.alphaS_NMDA, syn.tauS_NMDA, syn.alphaX_NMDA, syn.tauX_NMDA = params['gNMDA_PYso_IN'] * b2.siemens / b2.cm**2, 0 * b2.mV, 0.5 / b2.ms, 100 * b2.ms, 3.48 / b2.ms, 2 * b2.ms
    syn.deprFactor, syn.tauRes_NMDA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    
    draws = get_independent_draws(np.arange(len(src)), type_id=10, global_seed=config.randSeed, num_draws=3)
    syn.sNMDA = 0.0 + 0.1 * draws[0]
    syn.xNMDA = 0.0 + 0.1 * draws[1]
    syn.res_NMDA = 0.8 - 0.1 * draws[2]
    return syn

def make_IGABAA_IN_PYso(IN_group, PYso_group, params, n_neighbors=10, remove_recurrent=False):
    syn = _make_synapse(IN_group, PYso_group, 'GABAA', params, 11, 'GABAA_IN_PYso', pre_var='v', post_var='v_soma')
    src, _ = _nn_connect(syn, config.Ninh, config.Npy, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAA, syn.EGABAA, syn.alpha_GABAA, syn.tauGABAA = params['gGABAA_IN_PYso'] * b2.siemens / b2.cm**2, -70 * b2.mV, 1 / b2.ms, 5 * b2.ms
    syn.deprFactor, syn.tauRes_GABAA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    syn.propoCondMult, syn.propoTauMult = params['propoCondMult'], params['propoTauMult']
    
    draws = get_independent_draws(np.arange(len(src)), type_id=11, global_seed=config.randSeed, num_draws=2)
    syn.sGABAA = 0.0 + 0.1 * draws[0]
    syn.res_GABAA = 0.8 - 0.1 * draws[1]
    return syn

def make_IGABAA_IN_IN(IN_group, params, n_neighbors=10, remove_recurrent=True):
    syn = _make_synapse(IN_group, IN_group, 'GABAA', params, 12, 'GABAA_IN_IN', pre_var='v', post_var='v')
    src, _ = _nn_connect(syn, config.Ninh, config.Ninh, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAA, syn.EGABAA, syn.alpha_GABAA, syn.tauGABAA = 0.000825 * b2.msiemens / b2.cm**2, -70 * b2.mV, 1 / b2.ms, 5 * b2.ms
    syn.deprFactor, syn.tauRes_GABAA, syn.radius, syn.remove_recurrent_bool = 0.9, 400 * b2.ms, n_neighbors, remove_recurrent
    syn.propoCondMult, syn.propoTauMult = params['propoCondMult'], params['propoTauMult']
    
    draws = get_independent_draws(np.arange(len(src)), type_id=12, global_seed=config.randSeed, num_draws=2)
    syn.sGABAA = 0.0 + 0.1 * draws[0]
    syn.res_GABAA = 0.8 - 0.1 * draws[1]
    return syn

# =============================================================================
# INTRATHALAMIC SYNAPSES
# =============================================================================

def make_IAMPA_TC_RE(TC_group, RE_group, params):
    eqns = '''
    iAMPA_TC_RE_post = -(gAMPA / Npre) * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
    dsAMPA/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA) - sAMPA / tauAMPA : 1 (clock-driven)
    Npre   : 1
    Npost  : 1
    gAMPA  : siemens/meter**2
    EAMPA  : volt
    tauAMPA : second
    P_AMPA  : 1/second
    '''
    syn = b2.Synapses(TC_group, RE_group, model=eqns, method='euler', name='IAMPA_TC_RE')
    _all_to_all_connect(syn)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.tauAMPA, syn.P_AMPA = 0.4 * b2.msiemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms
    
    num_synapses = config.Ntc * config.Nre
    draws = get_independent_draws(np.arange(num_synapses), type_id=13, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    return syn

def make_IGABAA_RE_RE(RE_group, params):
    eqns = '''
    iGABAA_RE_RE_post = -propoCondMult * gGABAA / Npre * sGABAA * (v_post - EGABAA) : amp/meter**2 (summed)
    dsGABAA/dt = P_GABAA * (1 + tanh(v_pre / (4*mV))) * (1 - sGABAA) - sGABAA / (tauGABAA * propoTauMult) : 1 (clock-driven)
    Npre  : 1
    Npost : 1
    gGABAA : siemens/meter**2
    EGABAA : volt
    tauGABAA : second
    P_GABAA  : 1/second
    propoCondMult : 1
    propoTauMult  : 1
    '''
    syn = b2.Synapses(RE_group, RE_group, model=eqns, method='euler', name='IGABAA_RE_RE')
    _all_to_all_connect(syn)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAA, syn.EGABAA, syn.tauGABAA, syn.P_GABAA = 0.1 * b2.msiemens / b2.cm**2, -80 * b2.mV, 5 * b2.ms, 2 / b2.ms
    syn.propoCondMult, syn.propoTauMult = params['propoCondMult'], params['propoTauMult']
    
    num_synapses = config.Nre * config.Nre
    draws = get_independent_draws(np.arange(num_synapses), type_id=14, global_seed=config.randSeed, num_draws=1)
    syn.sGABAA = 0.0 + 0.1 * draws[0]
    return syn

def make_IGABAA_RE_TC(RE_group, TC_group, params):
    eqns = '''
    iGABAA_RE_TC_post = -propoCondMult * gGABAA / Npre * sGABAA * (v_post - EGABAA) : amp/meter**2 (summed)
    dsGABAA/dt = P_GABAA * (1 + tanh(v_pre / (4*mV))) * (1 - sGABAA) - sGABAA / (tauGABAA * propoTauMult) : 1 (clock-driven)
    Npre  : 1
    Npost : 1
    gGABAA : siemens/meter**2
    EGABAA : volt
    tauGABAA : second
    P_GABAA  : 1/second
    propoCondMult : 1
    propoTauMult  : 1
    '''
    syn = b2.Synapses(RE_group, TC_group, model=eqns, method='euler', name='IGABAA_RE_TC')
    _all_to_all_connect(syn)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAA, syn.EGABAA, syn.tauGABAA, syn.P_GABAA = 0.1 * b2.msiemens / b2.cm**2, -80 * b2.mV, 5 * b2.ms, 2 / b2.ms
    syn.propoCondMult, syn.propoTauMult = params['propoCondMult'], params['propoTauMult']
    
    num_synapses = config.Nre * config.Ntc
    draws = get_independent_draws(np.arange(num_synapses), type_id=15, global_seed=config.randSeed, num_draws=1)
    syn.sGABAA = 0.0 + 0.1 * draws[0]
    return syn

def make_IGABAB_RE_TC(RE_group, TC_group, params):
    eqns = '''
    iGABAB_RE_TC_post = -gGABAB / Npre * (sGABAB**4 / (sGABAB**4 + 100)) * (v_post - EGABAB) : amp/meter**2 (summed)
    drGABAB/dt = K1 * (2 * (1 + tanh(v_pre / (4*mV)))) * (1 - rGABAB) - K2 * rGABAB : 1 (clock-driven)
    dsGABAB/dt = K3 * rGABAB - K4 * sGABAB : 1 (clock-driven)
    Npre   : 1
    Npost  : 1
    gGABAB : siemens/meter**2
    EGABAB : volt
    K1     : 1/second
    K2     : 1/second
    K3     : 1/second
    K4     : 1/second
    '''
    syn = b2.Synapses(RE_group, TC_group, model=eqns, method='euler', name='IGABAB_RE_TC')
    _all_to_all_connect(syn)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gGABAB, syn.EGABAB, syn.K1, syn.K2, syn.K3, syn.K4 = 0.001 * b2.msiemens / b2.cm**2, -95 * b2.mV, 0.5 / b2.ms, 0.0012 / b2.ms, 0.18 / b2.ms, 0.034 / b2.ms
    
    num_synapses = config.Nre * config.Ntc
    draws = get_independent_draws(np.arange(num_synapses), type_id=16, global_seed=config.randSeed, num_draws=2)
    syn.rGABAB = 0.0 + 0.1 * draws[0]
    syn.sGABAB = 0.0 + 0.1 * draws[1]
    return syn

# =============================================================================
# THALAMOCORTICAL & CORTICOTHALAMIC SYNAPSES
# =============================================================================

def make_IAMPA_TC_PYdr(TC_group, PYdr_group, params, n_neighbors=10, remove_recurrent=False):
    eqns = '''
    normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
    iAMPA_TC_PYdr_post = -(gAMPA / normalizing_factor) * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
    dsAMPA/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA) - sAMPA / tauAMPA : 1 (clock-driven)
    Npre   : 1
    Npost  : 1
    gAMPA  : siemens/meter**2
    EAMPA  : volt
    tauAMPA : second
    P_AMPA : 1/second
    radius : 1
    remove_recurrent_bool : boolean
    '''
    # Update voltage references to use correct compartments
    eqns = _replace_voltage_refs(eqns, pre_var='v', post_var='v_dend')

    syn = b2.Synapses(TC_group, PYdr_group, model=eqns, method='euler', name='IAMPA_TC_PYdr')
    src, _ = _nn_connect(syn, config.Ntc, config.Npy, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.tauAMPA, syn.P_AMPA, syn.radius, syn.remove_recurrent_bool = params['gAMPA_TC_PYdr'] * b2.siemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms, n_neighbors, remove_recurrent
    
    draws = get_independent_draws(np.arange(len(src)), type_id=17, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    return syn

def make_IAMPA_TC_IN(TC_group, IN_group, params, n_neighbors=10, remove_recurrent=False):
    eqns = '''
    normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
    iAMPA_TC_IN_post = -(gAMPA / normalizing_factor) * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
    dsAMPA/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA) - sAMPA / tauAMPA : 1 (clock-driven)
    Npre   : 1
    Npost  : 1
    gAMPA  : siemens/meter**2
    EAMPA  : volt
    tauAMPA : second
    P_AMPA : 1/second
    radius : 1
    remove_recurrent_bool : boolean
    '''
    syn = b2.Synapses(TC_group, IN_group, model=eqns, method='euler', name='IAMPA_TC_IN')
    src, _ = _nn_connect(syn, config.Ntc, config.Ninh, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.tauAMPA, syn.P_AMPA, syn.radius, syn.remove_recurrent_bool = params['gAMPA_TC_IN'] * b2.siemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms, n_neighbors, remove_recurrent
    
    draws = get_independent_draws(np.arange(len(src)), type_id=18, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    return syn

def make_IAMPA_PYso_TC(PYso_group, TC_group, params, n_neighbors=10, remove_recurrent=False):
    eqns = '''
    normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
    iAMPA_PYso_TC_post = -(gAMPA / normalizing_factor) * sAMPA * (v_post - EAMPA) : amp/meter**2 (summed)
    dsAMPA/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA) - sAMPA / tauAMPA : 1 (clock-driven)
    Npre   : 1
    Npost  : 1
    gAMPA  : siemens/meter**2
    EAMPA  : volt
    tauAMPA : second
    P_AMPA : 1/second
    radius : 1
    remove_recurrent_bool : boolean
    '''
    # Update voltage references
    eqns = _replace_voltage_refs(eqns, pre_var='v_soma', post_var='v')

    syn = b2.Synapses(PYso_group, TC_group, model=eqns, method='euler', name='IAMPA_PYso_TC')
    src, _ = _nn_connect(syn, config.Npy, config.Ntc, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA, syn.EAMPA, syn.tauAMPA, syn.P_AMPA, syn.radius, syn.remove_recurrent_bool = params['gAMPA_PYso_TC'] * b2.siemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms, n_neighbors, remove_recurrent
    
    draws = get_independent_draws(np.arange(len(src)), type_id=19, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA = 0.0 + 0.1 * draws[0]
    return syn

def make_IAMPA_PYso_RE(PYso_group, RE_group, params, n_neighbors=10, remove_recurrent=False):
    eqns = '''
    normalizing_factor = clip((2*radius + (1 - int(remove_recurrent_bool))) / (Npost / Npre), 0, Npre) : 1
    iAMPA_PYso_RE_post = -(gAMPA_PYso_RE / normalizing_factor) * sAMPA_PYso_RE * (v_post - EAMPA_PYso_RE) : amp/meter**2 (summed)
    dsAMPA_PYso_RE/dt = P_AMPA * (1 + tanh(v_pre / (4*mV))) * (1 - sAMPA_PYso_RE) - sAMPA_PYso_RE / tauAMPA : 1 (clock-driven)
    Npre   : 1
    Npost  : 1
    gAMPA_PYso_RE   : siemens/meter**2
    EAMPA_PYso_RE   : volt
    tauAMPA : second
    P_AMPA : 1/second
    radius : 1
    remove_recurrent_bool : boolean
    '''
    # Update voltage references
    eqns = _replace_voltage_refs(eqns, pre_var='v_soma', post_var='v')

    syn = b2.Synapses(PYso_group, RE_group, model=eqns, method='euler', name='IAMPA_PYso_RE')
    src, _ = _nn_connect(syn, config.Npy, config.Nre, n_neighbors, remove_recurrent)
    syn.Npre = len(syn.source); syn.Npost = len(syn.target)
    syn.gAMPA_PYso_RE, syn.EAMPA_PYso_RE, syn.tauAMPA, syn.P_AMPA, syn.radius, syn.remove_recurrent_bool = params['gAMPA_PYso_RE'] * b2.siemens / b2.cm**2, 1 * b2.mV, 2 * b2.ms, 5 / b2.ms, n_neighbors, remove_recurrent
    
    draws = get_independent_draws(np.arange(len(src)), type_id=20, global_seed=config.randSeed, num_draws=1)
    syn.sAMPA_PYso_RE = 0.0 + 0.1 * draws[0]
    return syn
