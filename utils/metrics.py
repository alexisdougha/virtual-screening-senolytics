import math
import numpy as np


def EF_p_percent(
    y, y_pred, n_percent
):  # custom from https://gist.github.com/ravila4/26b6ceb21c7e87af80be01f4620a7a58
    """Calculates enrichment factor.
    Parameters:
    y - binary array of active/decoy status.
    y_pred - array of experimental scores.
    n_percent - a decimal percentage.
    """
    total_actives = len(y[y == 1])
    total_compounds = len(y)
    # Sort scores, while keeping track of active/decoy status
    # NOTE: This will be inefficient for large arrays
    labeled_hits = sorted(zip(y_pred, y), reverse=True)
    # Get top n percent of hits
    num_top = int(total_compounds * n_percent)
    top_hits = labeled_hits[0:num_top]
    num_actives_top = len([value for score, value in top_hits if value == 1])
    # Calculate enrichment factor
    return num_actives_top / (total_actives * n_percent)


def EF_max_p_percent(
    y, y_pred, n_percent
):  # custom from https://gist.github.com/ravila4/26b6ceb21c7e87af80be01f4620a7a58
    """Calculates enrichment factor.
    Parameters:
    y - binary array of active/decoy status.
    y_pred - array of experimental scores.
    n_percent - a decimal percentage.
    """
    total_actives = len(y[y == 1])
    total_compounds = len(y)
    # Sort scores, while keeping track of active/decoy status
    # NOTE: This will be inefficient for large arrays
    labeled_hits = sorted(zip(y_pred, y), reverse=True)
    # Get top n percent of hits
    num_top = int(total_compounds * n_percent)
    top_hits = labeled_hits[0:num_top]
    numerator = min(
        num_top, total_actives
    )  # according to Practical Model Selection for Prospective Virtual Screening
    # Calculate enrichment factor
    return numerator / (total_actives * n_percent)


def NEF_p_percent(y, y_pred, n_percent):  # metrics to use
    return EF_p_percent(y, y_pred, n_percent) / EF_max_p_percent(y, y_pred, n_percent)


def NEF_p_percent_for_tied(y, y_pred, n_percent):
    total_actives = len(y[y == 1])
    total_compounds = len(y)
    num_top = int(total_compounds * n_percent)
    labeled_hits = sorted(zip(y_pred, y), reverse=True)
    si_pred_last = labeled_hits[num_top][0]
    si_pred_after_last = labeled_hits[num_top + 1][0]

    if not si_pred_last == si_pred_after_last:
        # If the last predicted score is not tied with the next one, we can use the original NEF_p_percent
        return NEF_p_percent(y, y_pred, n_percent)

    # If the last predicted score is tied with the next one, we need to calculate NEF_p_percent for tied scores

    n_tied = len([value for score, value in labeled_hits if score == si_pred_last])
    seno_among_tied = len(
        [value for score, value in labeled_hits if score == si_pred_last and value == 1]
    )
    not_seno_among_tied = n_tied - seno_among_tied

    if seno_among_tied == 0 or not_seno_among_tied == 0:
        # If there are no senolytics or no non-senolytics among the tied scores, we can use the original NEF_p_percent
        return NEF_p_percent(y, y_pred, n_percent)

    n_seno_with_si_more_than_si_pred_last = len(
        [value for score, value in labeled_hits if score > si_pred_last and value == 1]
    )

    # If there are senolytics and non-senolytics among the tied scores, we need to calculate NEF_p_percent for tied scores
    # n1 is the number of compounds that must be considered in num_top (corresponding to top p %) when removing the compounds with si predicted > si_pred of tied compounds
    n1 = num_top - len([value for score, value in labeled_hits if score > si_pred_last])
    # n2 is the number of compounds that are tied but that will be considered outside of num_top
    n2 = n_tied - n1
    # i_min is the minimum number of senolytics that can be in n1 (positive, and may be > 0 if there are too many among the tied)
    i_min = max(0, seno_among_tied - n2)
    # i_max is the maximum number of senolytics that can be in n1 (not more than n1, and maybe even less if not enough senolytics among the tied)
    i_max = min(n1, seno_among_tied)
    res = 0
    for i in range(i_min, i_max + 1):
        # NEF_in_this_case is the enrichment factor for this case
        NEF_in_this_case = (i + n_seno_with_si_more_than_si_pred_last) / min(
            total_actives, num_top
        )
        # Now we need to calculate the number of permutations that can lead to this case
        # Choose which i senolytics will be in n1 among the seno_among_tied
        # Choose which n1 - i non-senolytics will be in n1 among the not_seno_among_tied
        # So the senolytics and non-senolytics in n2 are fixed (the rest of the tied compounds)
        # Now count the number of permutations that can lead to this case: n1 factorial * n2 factorial
        # Divide by all the possible permutations of the tied compounds: n_tied factorial
        # res += (math.comb(seno_among_tied, i) * math.comb(not_seno_among_tied, n1 - i) * math.factorial(n1)*math.factorial(n2)*NEF_in_this_case) / math.factorial(n_tied)
        # Simplifying the above line since n1 + n2 = n_tied
        res += (
            math.comb(seno_among_tied, i)
            * math.comb(not_seno_among_tied, n1 - i)
            * NEF_in_this_case
        ) / (math.comb(n_tied, n1))

    return res


def NEF_5_percent(y, y_pred):
    return NEF_p_percent_for_tied(y, y_pred, 0.05)


def NEF_10_percent(y, y_pred):
    return NEF_p_percent_for_tied(y, y_pred, 0.10)
