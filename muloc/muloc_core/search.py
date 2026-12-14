"""Shared search entry point for the full dataset and every resampling replicate."""
from muloc.muloc_core.greedy import run_greedy_muloc
from muloc.muloc_core.beam import run_beam_muloc


def run_search(class1_matrix, samples_status_table, position_info, max_loci=4,
               misclassification_penalty=1, min_new_class1_resolved=1,
               search_method='beam', beam_width=10):
    settings = dict(max_loci=max_loci, misclassification_penalty=misclassification_penalty,
                    min_new_class1_resolved=min_new_class1_resolved)
    if search_method == 'beam':
        return run_beam_muloc(class1_matrix, samples_status_table, position_info,
                              beam_width=beam_width, **settings)
    if search_method == 'greedy':
        return run_greedy_muloc(class1_matrix, samples_status_table, position_info, **settings)
    raise ValueError('search_method must be beam or greedy.')
