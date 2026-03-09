# merge_exchange_reactions.py

def merge_exchange_reactions(medium):
    """Function to merge duplicate exchange reactions by summing their concentrations.

    Parameters:
        medium (dataframe): Dataframe where first column represents reaction IDs and second column represents concentrations (mM).

    Returns:
        summed_medium (dict): Dictionary with unique reaction IDs as keys and summed concentrations as values.
    """
    summed_medium = medium.groupby("BiGG reaction ID")["Concentration (mM)"].sum()

    return summed_medium.to_dict()
