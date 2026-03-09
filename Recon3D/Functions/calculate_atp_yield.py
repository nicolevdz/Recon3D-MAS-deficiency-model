# calculate_atp_yield.py

import cobra
from cobra import flux_analysis

from Functions.solution_summary import solution_summary


def calculate_atp_yield(model, condition, source, objective = "ATPM", method = "loopless"):
    """
    Function to calculate total ATP yield and ATP per NADH/FADH2 from a carbon source under specified conditions.
    Uses 'ATPM' for total ATP yield, and 'ATPS4mi' for NADH/FADH2 efficiency.

    Parameters:
        model (cobra.Model): The model to use.
        objective (str): The objective function to optimise (default = "ATPM").
        condition (str): "aerobic" or "anaerobic".
        source (str): Exchange reaction ID for the carbon source (e.g., "EX_glc__D_e").
        method (str): Method for flux calculation (default = "loopless").

    Returns:
        string: ATP yield (objective value), NADH efficiency, and FADH2 efficiency.
    """

    def solve(m):
        if method == "loopless":
            return cobra.flux_analysis.loopless_solution(m)
        elif method == "pFBA":
            return cobra.flux_analysis.pfba(m)
        else:
            raise ValueError("method must be 'loopless' or 'pfba'")

    if condition == "anaerobic":
        medium = {
            source: 1,
            "EX_h2o_e": 1000,
            "EX_h_e": 1000,
            "EX_hco3_e": 1000
        }
    elif condition == "aerobic":
        medium = {
            source: 1,
            "EX_o2_e": 1000,
            "EX_h2o_e": 1000,
            "EX_h_e": 1000,
            "EX_hco3_e": 1000
        }
    else:
        raise ValueError("Invalid condition. Choose from 'anaerobic' or 'aerobic'.")

    model_copy = model.copy()
    model_copy.medium = medium
    
    # Calculate total ATP yield via ATPM
    model_copy.objective = objective
    solution_ATPM = solve(model_copy)
    ATP_yield = solution_ATPM.objective_value

    # Calculate ATP per NADH/FADH2 via ATPS4mi
    model_copy.objective = "ATPS4mi"
    solution_ATPS4mi = solve(model_copy)

    NADH_flux = solution_ATPS4mi.fluxes["NADH2_u10mi"]
    FADH2_flux = solution_ATPS4mi.fluxes["FADH2ETC"]
    ATP_flux = solution_ATPS4mi.objective_value

    total_electron_donors = NADH_flux + FADH2_flux

    if total_electron_donors > 0 and ATP_flux > 0:
        NADH_fraction = NADH_flux / total_electron_donors
        FADH2_fraction = FADH2_flux / total_electron_donors

        ATP_from_NADH = NADH_fraction * ATP_flux
        ATP_from_FADH2 = FADH2_fraction * ATP_flux

        if NADH_flux > 0:
            ATP_per_NADH = ATP_from_NADH / NADH_flux
            ATP_per_NADH_string = f"{ATP_per_NADH:.2f} ATP per NADH molecule."
        else:
            ATP_per_NADH_string = "Could not be calculated. Flux through NADH2_u10mi is zero."
        
        if FADH2_flux > 0:
            ATP_per_FADH2 = ATP_from_FADH2 / FADH2_flux
            ATP_per_FADH2_string = f"{ATP_per_FADH2:.2f} ATP per FADH2 molecule."
        else:
            ATP_per_FADH2_string = "Could not be calculated. Flux through FADH2ETC is zero."

    else:
        ATP_per_NADH_string = "Could not be calculated. Flux through NADH2_u10mi is zero."
        ATP_per_FADH2_string = "Could not be calculated. Flux through FADH2ETC is zero."

    return print(f"ATP yield from source '{source}' under {condition} conditions: {ATP_yield:.2f} ATP.\n"
            f"NADH efficiency: {ATP_per_NADH_string}\n"
            f"FADH2 efficiency: {ATP_per_FADH2_string}")