import json
import os

def py_to_ipynb(py_path, ipynb_path):
    print(f"Converting {os.path.basename(py_path)} to {os.path.basename(ipynb_path)}...")
    
    with open(py_path, 'r', encoding='utf-8') as f:
        lines = f.readlines()
        
    cells = []
    current_cell_type = 'code'
    current_cell_lines = []
    
    for line in lines:
        stripped = line.strip()
        # Check for cell markers
        if stripped.startswith("# %%"):
            # Save the accumulated cell if it has content
            if current_cell_lines:
                cells.append({
                    "cell_type": current_cell_type,
                    "metadata": {},
                    "source": current_cell_lines
                })
                current_cell_lines = []
            
            # Determine type of the new cell
            if stripped.startswith("# %% [markdown]"):
                current_cell_type = 'markdown'
            else:
                current_cell_type = 'code'
        else:
            # Process the cell line
            if current_cell_type == 'markdown':
                # Strip leading comment character '#' and at most one space
                if line.startswith("# "):
                    line_processed = line[2:]
                elif line.startswith("#"):
                    line_processed = line[1:]
                else:
                    line_processed = line
                current_cell_lines.append(line_processed)
            else:
                current_cell_lines.append(line)
                
    # Save the last cell
    if current_cell_lines:
        cells.append({
            "cell_type": current_cell_type,
            "metadata": {},
            "source": current_cell_lines
        })
        
    # Clean up empty code cells or cells containing only newlines at the boundaries
    final_cells = []
    for cell in cells:
        # For code cells, if they are empty or just have whitespace, we can skip or keep them
        # Let's keep them but clean up formatting
        # If it's markdown, make sure it has some text
        final_cells.append(cell)
        
    notebook = {
        "cells": final_cells,
        "metadata": {
            "kernelspec": {
                "display_name": "Python 3 (ipykernel)",
                "language": "python",
                "name": "python3"
            },
            "language_info": {
                "name": "python"
            }
        },
        "nbformat": 4,
        "nbformat_minor": 2
    }
    
    with open(ipynb_path, 'w', encoding='utf-8') as f:
        json.dump(notebook, f, indent=1)
    print(f"Successfully created {ipynb_path}!")

if __name__ == "__main__":
    base_dir = "/home/virendra/Study/IIT Delhi MSR EE/MSR Project/Anesthesia Computational Model/thalamocortical-propofol-soplata23"
    notebooks_dir = os.path.join(base_dir, "jupyter-notebooks")
    os.makedirs(notebooks_dir, exist_ok=True)
    
    # NEURON
    py_to_ipynb(
        os.path.join(base_dir, "NEURON-implementation", "Tutorial_NEURON.py"),
        os.path.join(notebooks_dir, "Tutorial_NEURON.ipynb")
    )
    
    # Brian 2
    py_to_ipynb(
        os.path.join(base_dir, "Brian2-implementation", "Tutorial_Brian2.py"),
        os.path.join(notebooks_dir, "Tutorial_Brian2.ipynb")
    )
    
    # Jaxley
    py_to_ipynb(
        os.path.join(base_dir, "Jaxley-implementation", "Tutorial_Jaxley.py"),
        os.path.join(notebooks_dir, "Tutorial_Jaxley.ipynb")
    )
