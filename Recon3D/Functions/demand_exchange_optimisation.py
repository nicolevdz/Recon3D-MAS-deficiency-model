# demand_exchange_optimisation.py

import pandas
import numpy as np
import cobra
from cobra import flux_analysis

def demand_exchange_optimisation(WT_model, KO_model, biomarkers, simulation_method="pFBA"):
    """
    Function to evaluate biomarkers in KO and WT models using Demand/Exchange optimisation,
    compare to experimental data, and calculate predictive capacity.

    Parameters:
        KO_model (cobra.Model): The KO model.
        WT_model (cobra.Model): The WT model.
        biomarkers (list): List of biomarkers to optimise.
        simulation_method (str): The simulation method to use (default is "pFBA").

    Returns:
        pandas.DataFrame: A dataframe containing the fluxes and comparison results.
    """

    WT_model_copy = WT_model.copy()
    KO_model_copy = KO_model.copy()

    # Predefined experimental (in vitro/in vivo) changes
    experimental_changes = [
        "increased",
        "increased",
        "increased",
        "decreased",
        "decreased",
        "increased",
        "increased",
        "increased",
        "increased"
    ]

    results = []
    correct_predictions = 0

    def classify_change(WT_flux, KO_flux):
        if abs(WT_flux) < 1e-9:
            return "unchanged" if abs(KO_flux) < 1e-9 else ("increased" if KO_flux > 0 else "decreased")
        else:
            if WT_flux < 0:
                percentage_change = ((KO_flux - WT_flux) / abs(WT_flux)) * -100
                if abs(percentage_change) < 1e-8:
                    return "unchanged"
                return "increased" if KO_flux < WT_flux else "decreased"
            else:
                percentage_change = ((KO_flux - WT_flux) / abs(WT_flux)) * 100
                if abs(percentage_change) < 1e-8:
                    return "unchanged"
                return "increased" if KO_flux > WT_flux else "decreased"

    for index, biomarker in enumerate(biomarkers):
        name = biomarker["name"]
        type_ = biomarker["type"]

        if type_ != "M":
            continue

        specimen = biomarker["specimen"]
        met_id = biomarker["metabolite_id"]

        if specimen in ["blood", "intracellular"]:
            met_obj = WT_model_copy.metabolites.get_by_id(met_id)
            demand_rxn_WT = WT_model_copy.add_boundary(met_obj, type="demand", reaction_id=f"DM_{met_id}")
            demand_rxn_KO = KO_model_copy.add_boundary(met_obj, type="demand", reaction_id=f"DM_{met_id}")
            reaction = f"DM_{met_id}"
        elif specimen == "urine":
            parts = met_id.rsplit("_", 1)
            met_id_exchange = f"{parts[0]}_e"
            met_obj = WT_model_copy.metabolites.get_by_id(met_id_exchange)
            exchange_rxn_WT = WT_model_copy.add_boundary(met_obj, type="exchange", reaction_id=f"EX_{met_id_exchange}")
            exchange_rxn_KO = KO_model_copy.add_boundary(met_obj, type="exchange", reaction_id=f"EX_{met_id_exchange}")
            reaction = f"EX_{met_id_exchange}"
        else:
            continue

        WT_model_copy.objective = reaction
        KO_model_copy.objective = reaction

        if simulation_method == "pFBA":
            solution_WT = flux_analysis.pfba(WT_model_copy)
            solution_KO = flux_analysis.pfba(KO_model_copy)
        elif simulation_method == "FBA":
            solution_WT = WT_model_copy.optimize()
            solution_KO = KO_model_copy.optimize()
        elif simulation_method == "loopless_FBA":
            solution_WT = flux_analysis.loopless_fba(WT_model_copy)
            solution_KO = flux_analysis.loopless_fba(KO_model_copy)
        elif simulation_method == "loopless_pFBA":
            solution_WT = flux_analysis.loopless_pfba(WT_model_copy)
            solution_KO = flux_analysis.loopless_pfba(KO_model_copy)
        else:
            raise ValueError(f"Unsupported simulation method: {simulation_method}")

        WT_flux = solution_WT.fluxes.get(reaction, 0)
        KO_flux = solution_KO.fluxes.get(reaction, 0)

        if specimen in ["blood", "intracellular"]:
            WT_model_copy.remove_reactions([demand_rxn_WT])
            KO_model_copy.remove_reactions([demand_rxn_KO])
        elif specimen == "urine":
            WT_model_copy.remove_reactions([exchange_rxn_WT])
            KO_model_copy.remove_reactions([exchange_rxn_KO])

        if abs(WT_flux) < 1e-9:
            percentage_change = np.nan
        else:
            percentage_change = ((KO_flux - WT_flux) / abs(WT_flux)) * 100

        direction = classify_change(WT_flux, KO_flux)
        experimental = experimental_changes[index]

        if direction == experimental:
            correct_predictions += 1

        results.append({
            "Biomarker": name,
            "Reaction": reaction,
            "WT flux": WT_flux,
            "KO flux": KO_flux,
            "Change (%)": percentage_change,
            "In vitro/In vivo": experimental,
            "In silico": direction
        })

    df = pandas.DataFrame(results)
    df["WT flux"] = df["WT flux"].round(10)
    df["KO flux"] = df["KO flux"].round(10)
    df["Change (%)"] = df["Change (%)"].round(2)

    print("\n" + df.to_string(index=False, col_space=25))

    predictive_capacity = (correct_predictions / len(biomarkers)) * 100
    print(f"\nPredictive capacity: {predictive_capacity:.2f}%")

    return
