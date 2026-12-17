# Google Colab & Jupyter Onboarding Tutorials

This directory contains self-contained pedagogical Jupyter Notebooks for onboarding to the biophysical thalamocortical network model (replicating Soplata et al., 2023) across three simulation environments:

1. **`Tutorial_NEURON.ipynb`** (NEURON implementation)
2. **`Tutorial_Brian2.ipynb`** (Brian 2 implementation)
3. **`Tutorial_Jaxley.ipynb`** (Jaxley implementation)

Additionally, it contains the `mod-files-notebook/` directory, which holds custom pointer-based NMODL mechanism code compiled dynamically by the NEURON notebook.

---

## 1. Running on Google Colab

Since Colab runs in an isolated remote environment, follow these steps to set up and run the notebooks:

### Step 1: Open the Notebook in Google Colab
- Go to [Google Colab](https://colab.research.google.com).
- Select the **GitHub** tab.
- Enter the URL of this repository.
- Click on the notebook you want to run (e.g., `Tutorial_NEURON.ipynb`).

### Step 2: Choose the Correct Runtime (Hardware Accelerator)
- In Google Colab, go to Menu -> **Runtime** -> **Change runtime type**.
- For `Tutorial_Jaxley.ipynb`, select **GPU** or **TPU** for maximum speed.
- For `Tutorial_Brian2.ipynb` and `Tutorial_NEURON.ipynb`, the standard **CPU** runtime is sufficient.

### Step 3: Setup the Workspace Directory in Colab (CRITICAL FOR NEURON)
The NEURON notebook requires compilation of the custom NMODL mechanisms in `mod-files-notebook/`. To make this directory available in your Colab instance:

Add a new code cell at the very top of the NEURON notebook and run:
```python
!git clone https://github.com/<YOUR_GITHUB_USERNAME>/<YOUR_REPOSITORY_NAME>.git
%cd <YOUR_REPOSITORY_NAME>/jupyter-notebooks
```
*Note: Replace the URL and directory name with your actual repository path.*

Once you run this, the working directory will contain `mod-files-notebook` and NEURON will compile the mechanisms automatically inside Cell 2.

### Step 4: Execute the Installation Cell (Cell 1)
Run Cell 1 in the notebook. This will detect that you are running in Colab and automatically run `pip install` for the required packages (`neuron`, `brian2`, or `jaxley`).

---

## 2. Running Locally

If you are running the notebooks locally:
1. Ensure your active environment has the required simulator installed (`neuron`, `brian2`, or `jaxley`).
2. Run the Jupyter server in this directory (`jupyter-notebooks/`):
   ```bash
   jupyter notebook
   ```
3. Open the corresponding notebook and run the cells sequentially (you can skip Cell 1, as local packages are already installed).
