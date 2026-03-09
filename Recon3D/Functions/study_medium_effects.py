# study_medium_effects.py

import itertools
import cobra
import pandas
from cobra import flux_analysis


def study_medium_effects(model, components, factors, objective = "BIOMASS_maintenance", simulation_method = "pFBA"):
    """
    Function to simulate the effect of modifying individual medium components on the objective flux.

    Parameters:
    - model (cobra.Model): The model.
    - components (list): List of 4 exchange reactions to modify (e.g., ['EX_glc__D_e', 'EX_lnlnca_e', ...]).
    - factors (list): List of multiplicative factors to apply (e.g., [0.25, 0.5, 2, 10]).
    - objective (str): The ID of the reaction to set as the objective (e.g., 'BIOMASS_reaction').
    - simulation_method (str): The simulation method ('loopless', 'pFBA', etc.).

    Returns:
    - dataframe (pandas.DataFrame): Each row contains the investigated medium component, the multiplication factor, and the resulting objective value.
    """

    original_bounds = {rxn_id: model.reactions.get_by_id(rxn_id).lower_bound for rxn_id in components}
    results = []

    for rxn_id in components:
        with model as temp_model:
            temp_model.objective = objective
            if simulation_method == "pFBA":
                solution = cobra.flux_analysis.pfba(temp_model)
            elif simulation_method == "loopless_pFBA":
                solution = cobra.flux_analysis.pfba(temp_model)
                solution = cobra.flux_analysis.loopless_solution(temp_model)
            elif simulation_method == "loopless_FBA":
                solution = temp_model.optimize()
                solution = cobra.flux_analysis.loopless_solution(temp_model)
            elif simulation_method == "FBA":
                solution = temp_model.optimize()
            else:
                raise ValueError(f"Unsupported simulation method: {simulation_method}")
            results.append({"component": rxn_id, "factor": 1.0, "flux": solution.objective_value})

        for factor in factors:
            with model as temp_model:
                temp_model.objective = objective
                rxn = temp_model.reactions.get_by_id(rxn_id)
                rxn.lower_bound = original_bounds[rxn_id] * factor

                if simulation_method == "pFBA":
                    solution = cobra.flux_analysis.pfba(temp_model)
                elif simulation_method == "loopless_pFBA":
                    solution = cobra.flux_analysis.pfba(temp_model)
                    solution = cobra.flux_analysis.loopless_solution(temp_model)
                elif simulation_method == "loopless_FBA":
                    solution = temp_model.optimize()
                    solution = cobra.flux_analysis.loopless_solution(temp_model)
                elif simulation_method == "FBA":
                    solution = temp_model.optimize()

                results.append({"component": rxn_id, "factor": factor, "flux": solution.objective_value})

    df = pandas.DataFrame(results)
    df.sort_values(by = ["component", "factor"], inplace = True, ignore_index = True)
    
    return df
