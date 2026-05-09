# Challenges in modelling redox metabolism: lessons from MDH2 deficiency in genome-scale metabolic reconstructions
This project is built up of the following files:
- COBRApy model Recon3D.ipynb: Notebook that guides you through the steps taken to adapt Recon3D.
- Notebook template.ipynb: Simplified notebook used to manually test different combinations of parameters for the model.
- pipeline.py: Python script used to automatically evaluate different combinations of parameters.
- powershell_script.ps1: Powershell script that runs the pipeline and helps prevent memory leakage. 

## Guide to setup the environment
1. Create a new environment in Anaconda via the prompt:
> conda create --name <my-env> python=3.10 #CPLEX Python API only supports up to and including python 3.10

2. Activate the newly created environment.
> conda activate <my-env>

3. Install the COBRApy package in the environment.
> conda install -c conda-forge cobra

4. Install the minimum required packages for this COBRApy project.
> conda install docplex, numpy, scipy, matplotlib, escher, openpyxl, pympler

5. Download the IBM files (version 22.1.1.0) into the "Program Files" folder on the C-drive. Then, open the Anaconda prompt as an administrator and enter:
> conda activate <my-env>  
> cd C:\Program Files\IBM\ILOG\CPLEX_Studio2211\python  
> python setup.py install

## Functions
- `calculate_atp_yield`: Function to calculate total ATP yield and ATP per NADH/FADH2 from a carbon source under specified conditions.

- `calculate_flux.py`: Function to convert metabolite concentrations (mM) in the medium into exchange fluxes ($\frac{\text{concentration} \cdot \text{volume}}{\text{gDW} \cdot \text{hr}}$).

- `demand_exchange_optimisation.py`: Function to evaluate biomarkers in KO and WT models using Demand/Exchange optimisation.

- `evaluate_biomarkers`: Function to evaluate biomarkers in KO and WT models using reaction or metabolite fluxes.

- `merge_exchange_reactions.py`: Function to merge duplicate exchange reactions by summing their concentrations.

- `respiratory_quotient.py`: Function to calculate the respiratory quotient (RQ).

- `solution_summary.py`: Function to summarise boundary metabolite fluxes from a COBRA solution object.

- `study_medium_effects.py`: Function to simulate the effect of modifying individual medium components on the objective flux.

- `test_arginine_synthesis.py`: Function to test whether the model can synthesise arginine from citrulline and aspartate.
