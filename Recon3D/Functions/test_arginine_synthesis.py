# test_arginine_synthesis.py

import cobra
from cobra import flux_analysis
from cobra import Reaction

def test_arginine_synthesis(model, simulation_method = "pFBA"):
    """
    Function to test whether the model can synthesise arginine from citrulline and aspartate.
    
    Parameters:
    - model (cobra.Model): The model.
    - simulation_method (str): The method to use for simulation (default: "pFBA").
    
    Returns:
    - string: Flux through arginine synthesis reaction (objective value).
    """
    model_copy = model.copy()

    ARGSS_ub = model_copy.reactions.get_by_id("ARGSS").upper_bound
    ARGSL_ub = model_copy.reactions.get_by_id("ARGSL").upper_bound
    limiting_ub = min(ARGSS_ub, ARGSL_ub)

    pseudo_rxn = Reaction("pseudo_arg_synthesis")
    pseudo_rxn.name = "Arginine synthesis from citrulline (pseudo)"
    pseudo_rxn.lower_bound = 0
    pseudo_rxn.upper_bound = limiting_ub

    pseudo_rxn.add_metabolites({
        model_copy.metabolites.get_by_id("citr__L_c"): -1.0,
        model_copy.metabolites.get_by_id("asp__L_c"): -1.0,
        model_copy.metabolites.get_by_id("atp_c"): -1.0,
        model_copy.metabolites.get_by_id("amp_c"): 1.0,
        model_copy.metabolites.get_by_id("h_c"): 1.0,
        model_copy.metabolites.get_by_id("ppi_c"): 1.0,
        model_copy.metabolites.get_by_id("arg__L_c"): 1.0,
        model_copy.metabolites.get_by_id("fum_c"): 1.0
    })

    model_copy.add_reactions([pseudo_rxn])
    model_copy.objective = "pseudo_arg_synthesis"

    if simulation_method == "pFBA":
        solution = flux_analysis.pfba(model_copy)
    elif simulation_method == "FBA":
        solution = model_copy.optimize()
    elif simulation_method == "loopless_pFBA":
        solution = flux_analysis.pfba(model_copy)
        solution = flux_analysis.loopless_solution(model_copy)
    elif simulation_method == "loopless_FBA":
        solution = model_copy.optimize()
        solution = flux_analysis.loopless_solution(model_copy)

    print(f"Arginine synthesis flux: {solution.objective_value}")
    print(f"Arginine synthesis bounds: {pseudo_rxn.bounds}")

    return