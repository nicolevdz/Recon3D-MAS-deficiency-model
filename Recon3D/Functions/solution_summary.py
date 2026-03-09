# solution_summary.py

import pandas
from cobra import flux_analysis
from cobra.flux_analysis import flux_variability_analysis


def solution_summary(model, simulation_method = "pFBA", objective = "BIOMASS_maintenance", element = "C", threshold = 1e-6, fva = None):
    """
    Function to summarise boundary metabolite fluxes using an internal optimisation method.
    This function includes exchange, demand, and sink reactions, and optionally includes
    minimum and maximum flux ranges based on Flux Variability Analysis (FVA).

    The summary is printed as two tables: one for uptake (negative fluxes) and one for secretion (positive fluxes).
    Each flux is weighted by the number of atoms of a specified element (e.g. carbon) and expressed as a percentage 
    of the total element-weighted flux in its category.

    If a value is provided for `fva` (e.g. 0.9), the function performs FVA to calculate the minimum and
    maximum allowable fluxes for each boundary reaction at that fraction of the optimal objective.

    Parameters:
        model (cobra.Model): The metabolic model used for simulation.
        simulation_method (str): The optimisation method to use (default: "pFBA").
        objective (list or str): The objective to optimise, either as a list (objective_expression, objective_function) or a string.
        element (str): The atomic element to use for weighted flux calculation (default: "C" for carbon).
        threshold (float): Minimum absolute flux to display (default: 1e-6).
        fva (float or None): If provided, perform FVA at the given fraction of optimal objective.
                             If None, skip FVA.

    Returns:
        str: Prints the objective and formatted flux summary tables to the console.
    """

    biomass_rxn = model.reactions.get_by_id("BIOMASS_maintenance")
    ATP_hydrolysis_rxn = model.reactions.get_by_id("ATPM")
    TCA_rxns = [model.reactions.get_by_id(rxn) for rxn in ["PDHm", "PCm", "CSm", "ACONTm", "ICDHxm", "ICDHym", "AKGDm", "SUCOAS1m", "SUCD1m", "FUMm", "MDHm"]]

    biomass_weight = 0.7
    ATP_hydrolysis_weight = 0.1
    TCA_individual_weight = 0.2 / len(TCA_rxns)

    combined_objective = biomass_weight * biomass_rxn.flux_expression + ATP_hydrolysis_weight * ATP_hydrolysis_rxn.flux_expression + sum(TCA_individual_weight * rxn.flux_expression for rxn in TCA_rxns)

    objective_dict = {
    "BIOMASS_maintenance": biomass_rxn,
    "ATPM": ATP_hydrolysis_rxn,
    "combined_objective": combined_objective
    }
    
    model.objective = objective_dict[objective]

    if simulation_method == "pFBA":
        solution = flux_analysis.pfba(model)
    elif simulation_method == "FBA":
        solution = model.optimize()
    elif simulation_method == "loopless_pFBA":
        solution = flux_analysis.pfba(model)
        solution = flux_analysis.loopless_solution(model)
    elif simulation_method == "loopless_FBA":
        solution = model.optimize()
        solution = flux_analysis.loopless_solution(model)
    
    boundary_rxns = [
        rxn for rxn in model.reactions
        if rxn.id.startswith(("EX_", "DM_", "SK_")) and len(rxn.metabolites) == 1
    ]
    boundary_ids = [rxn.id for rxn in boundary_rxns]

    if fva is not None:
        fva_result = flux_variability_analysis(model, reaction_list = boundary_ids, fraction_of_optimum = fva)
    else:
        fva_result = None

    uptake_data = []
    secretion_data = []

    for rxn in boundary_rxns:
        flux = solution.fluxes.get(rxn.id, 0.0)
        if abs(flux) < threshold:
            continue

        met = list(rxn.metabolites.keys())[0]
        element_count = met.elements.get(element, 0)
        element_flux = abs(flux) * element_count

        row = {
            "Metabolite": met.id,
            "Reaction": rxn.id,
            "Flux": flux,
            f"{element}-Number": element_count,
            f"{element}-Flux": element_flux
        }

        if fva_result is not None:
            row["Minimum"] = fva_result.loc[rxn.id, "minimum"]
            row["Maximum"] = fva_result.loc[rxn.id, "maximum"]

        if flux < 0:
            uptake_data.append(row)
        else:
            secretion_data.append(row)

    uptake_df = pandas.DataFrame(uptake_data)
    secretion_df = pandas.DataFrame(secretion_data)

    if not uptake_df.empty:
        total = uptake_df[f"{element}-Flux"].sum()
        uptake_df[f"{element}-Flux"] = uptake_df[f"{element}-Flux"] / total
        uptake_df[f"{element}-Flux"] = uptake_df[f"{element}-Flux"].map(lambda x: f"{x:.2%}")

        uptake_df["Flux"] = uptake_df["Flux"].map(lambda x: f"{x:.6f}" if abs(x) >= 1e-4 else f"{x:.3e}")
        if "Minimum" in uptake_df.columns:
            uptake_df["Minimum"] = uptake_df["Minimum"].map(lambda x: f"{x:.6f}" if abs(x) >= 1e-4 else f"{x:.3e}")
        if "Maximum" in uptake_df.columns:
            uptake_df["Maximum"] = uptake_df["Maximum"].map(lambda x: f"{x:.6f}" if abs(x) >= 1e-4 else f"{x:.3e}")

        uptake_df = uptake_df.sort_values(by = "Reaction")
    
    if not secretion_df.empty:
        total = secretion_df[f"{element}-Flux"].sum()
        secretion_df[f"{element}-Flux"] = secretion_df[f"{element}-Flux"] / total
        secretion_df[f"{element}-Flux"] = secretion_df[f"{element}-Flux"].map(lambda x: f"{x:.2%}")

        secretion_df["Flux"] = secretion_df["Flux"].map(lambda x: f"{x:.6f}" if abs(x) >= 1e-4 else f"{x:.3e}")
        if "Minimum" in secretion_df.columns:
            secretion_df["Minimum"] = secretion_df["Minimum"].map(lambda x: f"{x:.6f}" if abs(x) >= 1e-4 else f"{x:.3e}")
        if "Maximum" in secretion_df.columns:
            secretion_df["Maximum"] = secretion_df["Maximum"].map(lambda x: f"{x:.6f}" if abs(x) >= 1e-4 else f"{x:.3e}")

        secretion_df = secretion_df.sort_values(by = "Reaction")
    
    if simulation_method in ["FBA", "loopless_FBA", "loopless_pFBA"]:
        obj = model.objective
        obj_expr = str(obj.expression)
        obj_val = solution.objective_value
    if simulation_method == "pFBA":
        if objective in ["BIOMASS_maintenance", "ATPM"]:
            obj = model.objective
            obj_expr = str(obj.expression)
            obj_val = solution.fluxes[str(objective)]
        elif objective == "combined_objective":
            obj = model.objective
            obj_expr = objective_dict[objective]

            obj_val = biomass_weight * solution.fluxes["BIOMASS_maintenance"] + ATP_hydrolysis_weight * solution.fluxes["ATPM"] + sum(TCA_individual_weight * solution.fluxes[rxn.id] for rxn in TCA_rxns)


    total_flux = sum(abs(solution.fluxes.values))


    info = (
        f"Objective:\n{obj.direction} {obj_expr} = {obj_val:.16g}\n"
        f"Total absolute flux: {total_flux:.6f}\n"
    )

    if not uptake_df.empty:
        info += "\nUptake\n"
        info += uptake_df.to_string(index=False)
    else:
        info += "\nNo uptake fluxes above threshold."

    if not secretion_df.empty:
        info += "\nSecretion\n"
        info += secretion_df.to_string(index=False)
    else:
        info += "\nNo secretion fluxes above threshold."

    print(info)
    return