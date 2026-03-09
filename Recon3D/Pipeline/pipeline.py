import cobra
import numpy as np
import scipy
import pandas
import time
import matplotlib.pyplot as plt
import cplex
import re
import sklearn
import sys
import os
import datetime
import escher
import contextlib
from pympler import asizeof

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

def print_variable_memory_usage(variables: dict, top_n = 10):
    usage = {k: asizeof.asizeof(v) for k, v in variables.items()}
    sorted_usage = sorted(usage.items(), key = lambda x: x[1], reverse = True)
    df = pandas.DataFrame(sorted_usage, columns = ["Variable", "Size (bytes)"])
    df["Size (MB)"] = df["Size (bytes)"] / 1024**2
    print("\nTop memory-using variables:")
    print(df.head(top_n).to_string(index=False))

def automation(notebook_name, medium, lower_bound, MAS_directionality, objective_function, objective):
    """
    Function to run a complete metabolic model simulation pipeline under specified parameter conditions.

    This function:
    - Applies a given medium to the model.
    - Constrains key reactions based on directionality and minimal flux requirements.
    - Sets the objective function (BIOMASS_maintenance, ATP hydrolysis, or combined objective function for BIOMASS_maintenance and TCA flux).
    - Prints solution summaries and pathway fluxes.
    - Generates Escher visualisation maps of flux distributions.
    - Saves all outputs to structured .txt and .html files.

    Parameters:
        notebook_name (str): Unique identifier used in naming output files.
        medium (dict): Exchange reaction IDs (BiGG) mapped to flux values (true_medium, true_medium_FBS, infinite_medium).
        lower_bound (str or int): Lower bound to apply to selected reactions ("unconstrained", 1e-6, 1e-5, 0.1, 10).
        MAS_directionality (str): MAS direction constraint ("forward", "reversible").
        objective_function (cobra.Objective or symbolic expression): Objective to optimise during simulation.

    Returns:
        str: A message indicating the completion of the run, including the notebook name and timestamp.
    """

    timestamp_start = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    print(f"Run timestamp: {timestamp_start}")
    print(f"Running automation for:")
    print(f"  notebook_name:        {notebook_name}")
    print(f"  medium:               {medium[0]}, {medium[1]}")
    print(f"  lower_bound:          {lower_bound}")
    print(f"  MAS_directionality:   {MAS_directionality}")
    print(f"  objective_function:   {objective_function}")
    print("-" * 60)

    print("\n")

    print_variable_memory_usage(locals())

    print("-" * 60)

    print("\n")

    model = recon3d.copy()

    new_rxns = []

    for rxn_id, flux in medium[1].items():
        if rxn_id not in model.exchanges:
            new_rxn = cobra.Reaction(rxn_id)
            new_rxn.lower_bound = -flux
            new_rxn.upper_bound = 1000

            met_id = rxn_id.replace("EX_", "")
            
            # Check if the metabolite exists, if not, create a dummy one
            if met_id in model.metabolites:
                metabolite_obj = model.metabolites.get_by_id(met_id)
            else:
                # Create dummy metabolite with compartment "e" if not found
                metabolite_obj = cobra.Metabolite(
                    id = met_id,
                    name = met_id,
                    compartment = "e"
                )
                model.add_metabolites([metabolite_obj])

            new_rxn.add_metabolites({metabolite_obj: -1})
            model.add_reactions([new_rxn])
            new_rxns.append(new_rxn)
            #print(f"Added exchange reaction: {rxn_id} (Lower bound: {new_rxn.lower_bound}, Upper bound: {new_rxn.upper_bound})")

    # 1. Applying medium constraints
    model.medium = medium[1]

    # Also make sure to leave the uptake of oxygen, water, hydrogen, and bicarbonate unconstrained
    for rxn in ["EX_o2_e", "EX_h2o_e", "EX_h_e", "EX_hco3_e"]:
        model.reactions.get_by_id(rxn).lower_bound = -1000
        #if rxn == "EX_o2_e":
            #model.reactions.get_by_id(rxn).upper_bound = 0


    # 2. Setting lower bounds of essential reactions
    original_bounds = {}  # Dictionary to store original values

    if lower_bound in [1e-6, 1e-5, 0.1, 10]:
        target_pathways = ["MAS", "Glycolysis", "TCA", "Oxidative phosphorylation"]
        exclude_rxn = {"ICDHym", "SUCOASm"}  

        # Reactions for which a "lower bound" means enforcing negative flux:
        # lb = -1000, ub = 0 - lower_bound
        inverse_logic_rxns = {"SUCOAS1m", "ASPTAm", "MDH", "PGK", "PGM"}

        for pathway in target_pathways:
            for rxn_id in relevant_pathways[pathway]:
                try:
                    rxn = model.reactions.get_by_id(rxn_id)

                    # Store original bounds
                    original_bounds[rxn_id] = (rxn.lower_bound, rxn.upper_bound)

                    if rxn_id in exclude_rxn:
                        # Keep this reaction unconstrained in the desired direction.
                        if rxn_id == "ICDHym":
                            rxn.lower_bound = 0
                        elif rxn_id == "SUCOASm":
                            rxn.upper_bound = 0

                    elif rxn_id in inverse_logic_rxns:
                        # Interpret 'lower_bound' as a minimum flux in the negative direction.
                        rxn.lower_bound = -1000                
                        rxn.upper_bound = 0 - lower_bound  # 0 - lower_bound

                    else:
                        rxn.lower_bound = lower_bound

                except KeyError:
                    print(f"Reaction {rxn_id} not found in model.")

        #print(f"Lower bound set to {lower_bound} for all applicable reactions.")
    #else:
        #print("Leaving lower bound unconstrained.")


    # 3. Setting MAS directionality
    mas_rxns = relevant_pathways["MAS"]

    if MAS_directionality == "forward":
        for rxn_id in mas_rxns:
            try:
                rxn = model.reactions.get_by_id(rxn_id)

                if lower_bound in [1e-6, 1e-5, 0.1, 10]:
                    pass

                else:
                    if rxn_id in ["MDH", "ASPTAm"]:
                        rxn.upper_bound = 0
                    else:
                        rxn.lower_bound = 0

            except KeyError:
                print(f"Reaction {rxn_id} not found in model.")
    #else:
        #print("MAS directionality left unconstrained.")


    # 4. Defining objective function
    model.objective = objective_function

    # 5. Flux Balance Analysis
    print("1. Running pFBA for the unconstrained WT model")
    WT_model = model.copy()

    # from escher import Builder
    # builder = Builder(map_json = "Recon3D/Data/Visualisation/Recon3D_map_alternative_pathways.json", model = model)
    # builder.highlight_missing = True

    from cobra import flux_analysis
    try:
        pFBA_solution_WT = cobra.flux_analysis.pfba(WT_model)
        print(WT_model.summary(pFBA_solution_WT))

        print("\n")

        print(respiratory_quotient(pFBA_solution_WT))

        print("\n" * 2)

        print("1.1. Visualising pFBA results for relevant pathways of the unconstrained WT model")
        for pathway, reactions in relevant_pathways.items():
            print(f"\nPathway: {pathway}")
            print(f"{'Reaction':<20} {'Flux':>15} {'Lower bound':>20} {'Upper bound':>20}")
            print("-" * 75)
            
            for rxn_id in reactions:
                if rxn_id in WT_model.reactions:
                    rxn = WT_model.reactions.get_by_id(rxn_id)
                    flux = pFBA_solution_WT.fluxes.get(rxn_id, "NA")
                    print(f"{rxn_id:<20} {flux:>15.6f} {rxn.lower_bound:>20.6f} {rxn.upper_bound:>20.6f}")
                else:
                    print(f"{rxn_id:<20} {'Not in model':>15}")

        print("\n" * 2)

        #print("1.2. Investigate the effect of small changes in the medium components on the objective value of the unconstrained WT model.")
        #study_medium_effects(WT_model, components = ["EX_glc__D_e", "EX_lnlnca_e", "EX_lnlc_e", "EX_gln__L_e"], factors = [0.5, 2, 10])

        #print("\n" * 2)
    except:
        print("Error during pFBA for WT model. Applied constraints are likely too strict or the model is infeasible.")
        print("\n" * 5)

    print("1.3. Testing arginine synthesis in the unconstrained WT model")

    try:
        test_arginine_synthesis(WT_model, simulation_method = "loopless_pFBA")
        
        print("\n" * 2)
    except:
        print("Error during calculating arginine synthesis for WT model. Applied constraints are likely too strict or the model is infeasible.")
    
    print("1.4. Calculate ATP yield for the unconstrained WT model under different conditions and sources.")
    try:
        calculate_atp_yield(WT_model, condition = "aerobic", source = "EX_glc__D_e")
        print("\n")
    except:
        print("Error during calculating ATP yield for WT model under aerobic glucose condition.")
        print("\n")

    try:
        calculate_atp_yield(WT_model, condition = "anaerobic", source = "EX_glc__D_e")
        print("\n")
    except:
        print("Error during calculating ATP yield for WT model under anaerobic glucose condition.")
        print("\n")

    try:
        calculate_atp_yield(WT_model, condition = "aerobic", source = "EX_hdca_e", objective = "ATPS4mi")
        print("\n")
    except:
        print("Error during calculating ATP yield for WT model under aerobic palmitate condition with ATPS4mi as objective.")
        print("\n")
    try:
        calculate_atp_yield(WT_model, condition = "aerobic", source = "EX_hdca_e")
        print("\n" * 5)
    except:
        print("Error during calculating ATP yield for WT model under aerobic palmitate condition with ATPM as objective.")
        print("\n" * 5)

    # 6. Knockout of MAS components
    print("2. Running pFBA for the unconstrained KO model")

    KO_model = model.copy()
    KO_model.reactions.get_by_id("MDHm").knock_out()

    try:
        pFBA_solution_KO = cobra.flux_analysis.pfba(KO_model)
        print(KO_model.summary(pFBA_solution_KO))

        print("\n")

        print(respiratory_quotient(pFBA_solution_KO))

        print("\n" * 2)

        print("2.1. Visualising pFBA results for relevant pathways of the unconstrained KO model")
        for pathway, reactions in relevant_pathways.items():
            print(f"\nPathway: {pathway}")
            print(f"{'Reaction':<20} {'Flux':>15} {'Lower bound':>20} {'Upper bound':>20}")
            print("-" * 75)
            
            for rxn_id in reactions:
                if rxn_id in KO_model.reactions:
                    rxn = KO_model.reactions.get_by_id(rxn_id)
                    flux = pFBA_solution_KO.fluxes.get(rxn_id, "NA")
                    print(f"{rxn_id:<20} {flux:>15.6f} {rxn.lower_bound:>20.6f} {rxn.upper_bound:>20.6f}")
                else:
                    print(f"{rxn_id:<20} {'Not in model':>15}")
                    
        print("\n" * 2)
        #print("2.2. Investigate the effect of small changes in the medium components on the objective value of the unconstrained KO model.")
        #study_medium_effects(KO_model, components = ["EX_glc__D_e", "EX_lnlnca_e", "EX_lnlc_e", "EX_gln__L_e"], factors = [0.5, 2, 10])
    except:
        print("Error during pFBA for KO model. Applied constraints are likely too strict or the model is infeasible.")
        print("\n" * 5)

        #print("\n" * 2)
    print("2.3. Testing arginine synthesis in the unconstrained KO model")
    try:
        test_arginine_synthesis(KO_model, simulation_method = "loopless_pFBA")
        
        print("\n" * 2)
    except:
        print("Error during calculating arginine synthesis for KO model. Applied constraints are likely too strict or the model is infeasible.")

    print("2.4. Calculate ATP yield for the unconstrained KO model under different conditions and sources.")
    try:
        calculate_atp_yield(KO_model, condition = "aerobic", source = "EX_glc__D_e")
        print("\n")
    except:
        print("Error during calculating ATP yield for KO model under aerobic glucose condition.")
        print("\n")
    try:
        calculate_atp_yield(KO_model, condition = "anaerobic", source = "EX_glc__D_e")
        print("\n")
    except:
        print("Error during calculating ATP yield for KO model under anaerobic glucose condition.")
        print("\n")
    try:
        calculate_atp_yield(KO_model, condition = "aerobic", source = "EX_hdca_e", objective = "ATPS4mi")
        print("\n")
    except:
        print("Error during calculating ATP yield for KO model under aerobic palmitate condition with ATPS4mi as objective.")
        print("\n")
    try:
        calculate_atp_yield(KO_model, condition = "aerobic", source = "EX_hdca_e")
        print("\n" * 5)
    except:
        print("Error during calculating ATP yield for KO model under aerobic palmitate condition with ATPM as objective.")
        print("\n" * 5)

    print("3. Evaluating results for known biomarkers of MDH2 deficiency in the unconstrained models")
    print("3.1. P-optimisation method")
    try:
        evaluate_biomarkers(WT_model, KO_model, biomarkers)
    except:
        print("Error evaluating biomarkers for MDH2 deficiency using P-optimisation method. Check the model structure or applied parameters.")

    print("\n" * 2)
    print("3.2. DE-optimisation method")
    try:
        demand_exchange_optimisation(WT_model, KO_model, biomarkers)
    except:
        print("Error evaluating biomarkers for MDH2 deficiency using DE-optimisation method. Check the model structure or applied parameters.")

    print("\n" * 5)


    timestamp_end = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    message = f"Finished running automation for {notebook_name} at {timestamp_end}."
    print(message)
    return message

from Functions import calculate_atp_yield, calculate_flux, demand_exchange_optimisation, evaluate_biomarkers, merge_exchange_reactions, respiratory_quotient, solution_summary, study_medium_effects, test_arginine_synthesis
cobra_config = cobra.Configuration()
cobra_config.solver = "cplex"
cobra_config.tolerance = 1e-9


recon3d = cobra.io.load_json_model("Recon3D/Data/Recon3D_modified.json")


recon3d.reversibility_info = {
    rxn.id: ("forward" if rxn.lower_bound >= 0 and rxn.upper_bound > 0 else
             "reverse" if rxn.upper_bound <= 0 and rxn.lower_bound < 0 else
             "reversible")
    for rxn in recon3d.reactions
}


relevant_pathways = {
    "MAS": ["MDH", "MDHm", "AKGMALtm", "ASPGLUm", "ASPTA", "ASPTAm"],
    "Glycolysis": ["HEX1", "PGI", "PFK", "FBA", "TPI", "GAPD", "PGK", "PGM", "ENO", "PYK"],
    "Anaerobic glycolysis": ["LDH_D", "LDH_L"], 
    "Glutaminolysis": ["GLNtm", "GLNtm_1", "GLUN", "GLUNm", "GLUt2m", "GDHm", "GLUDym"],
    "PPP": ["G6PDH2c", "G6PDH2r", "PGL", "GND", "RPE", "RPI", "TKT1", "TKT2", "TALA"],
    "TCA": ["PDHm", "PCm", "CSm", "ACONTm", "ICDHxm", "ICDHym", "AKGDm", "SUCOAS1m", "SUCOASm", "SUCD1m", "FUMm", "MDHm"],
    "Beta oxidation (odd)": ["FAOXC7C5m", "FAOXC5C3x", "MMCDm", "MMEm", "MMMm", "SUCOASm"],
    "Beta oxidation (even)": ["FACOAL80", "FAOXC8C6m", "FAOXC6C4m", "FAOXC4020m"],
    "Oxidative phosphorylation": ["NADH2_u10mi", "FADH2ETC", "CYOR_u10mi", "CYOOm2i", "ATPS4mi"],
    "TAG synthesis": ["GPAM_hs_1", "AGPAT1_1", "AGPAT4", "PPAP", "MOGAT", "DGAT"]
}

biomarkers = [
    {"name": "L-Malate", "type": "M", "metabolite_id": "mal__L_c", "specimen": "urine"},
    {"name": "L-Lactate", "type": "M", "metabolite_id": "lac__L_c", "specimen": "blood"},
    {"name": "L-Lactate dehydrogenase", "type": "P", "reaction_id": "LDH_L"},
    {"name": "L-Serine", "type": "M", "metabolite_id": "ser__L_c", "specimen": "intracellular"},
    {"name": "Phosphoglycerate dehydrogenase", "type": "P", "reaction_id": "PGDH"},
    {"name": "Fumarate", "type": "M", "metabolite_id": "fum_c", "specimen": "urine"},
    {"name": "Succinate", "type": "M", "metabolite_id": "succ_c", "specimen": "urine"},
    {"name": "Glycerol 3-phosphate", "type": "M", "metabolite_id": "g3p_c", "specimen": "blood"},
    {"name": "Glycerol 3-phosphate dehydrogenase", "type": "P", "reaction_id": "G3PDH"}
]

true_medium = pandas.read_csv("Recon3D/Data/Medium/true_medium.csv", delimiter = ",")
true_medium_FBS = pandas.read_csv("Recon3D/Data/Medium/true_medium_FBS.csv", delimiter = ",")
infinite_medium = pandas.read_csv("Recon3D/Data/Medium/infinite_medium.csv", delimiter = ",")

true_medium = dict(zip(true_medium["BiGG Reaction ID"], true_medium["Flux"]))
true_medium_FBS = dict(zip(true_medium_FBS["BiGG Reaction ID"], true_medium_FBS["Flux"]))
infinite_medium = dict(zip(infinite_medium["BiGG Reaction ID"], infinite_medium["Flux"]))

results_overview = pandas.read_csv("Recon3D/Data/Results/results_overview_reduced.csv", delimiter = ",")

biomass_rxn = recon3d.reactions.get_by_id("BIOMASS_maintenance")
ATP_hydrolysis_rxn = recon3d.reactions.get_by_id("ATPM")
TCA_rxns = [
    recon3d.reactions.get_by_id(rxn)
    for rxn in relevant_pathways["TCA"]
    if rxn != "ICDHym"
]

biomass_weight = 0.7
ATP_hydrolysis_weight = 0.1
TCA_individual_weight = 0.2 / len(TCA_rxns)

combined_objective = (
    biomass_weight * biomass_rxn.flux_expression
    + ATP_hydrolysis_weight * ATP_hydrolysis_rxn.flux_expression
    + sum(
        (
            -TCA_individual_weight if rxn.id == "SUCOAS1m"
            else TCA_individual_weight
        ) * rxn.flux_expression
        for rxn in TCA_rxns
    )
)

#####################################################################################################################################################################################################

medium_dict = {
    "true_medium": true_medium,
    "true_medium_FBS": true_medium_FBS,
    "infinite_medium": infinite_medium
}

objective_dict = {
    "BIOMASS_maintenance": recon3d.reactions.get_by_id("BIOMASS_maintenance"),
    "ATPM": recon3d.reactions.get_by_id("ATPM"),
    "combined_objective": combined_objective
}

if "Status" not in results_overview.columns:
    results_overview["Status"] = ""

for idx, row in results_overview.iterrows():
    if row["Status"] == "Completed":  
        continue

    file_path = f"Recon3D/Data/Results/{row['File_name']}.txt"

    try:
        with open(file_path, "w", encoding = "utf-8") as f:
            with contextlib.redirect_stdout(f):

                try: 
                    lower_bound = float(row["Lower_bound"])
                except: 
                    lower_bound = row["Lower_bound"]

                automation(
                    notebook_name = row["File_name"],
                    medium = [row["Medium"], medium_dict[row["Medium"]]],
                    lower_bound = lower_bound,
                    MAS_directionality = row["MAS_directionality"],
                    objective_function = objective_dict[row["Objective_function"]],
                    objective = row["Objective_function"]
                )

        results_overview.at[idx, "Status"] = "Completed"
        results_overview.to_csv("Recon3D/Data/Results/results_overview_reduced.csv", index = False)

    except Exception as e:
        print(f"Error in {row['File_name']}: {e}", file = sys.__stdout__)