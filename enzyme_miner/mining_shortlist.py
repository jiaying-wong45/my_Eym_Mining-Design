"""Nominate a second source's candidates when the first choices disagree."""


SHORTLIST_K = 10
HEAD_SIZE = 3


def shortlist_nominees(current_rank, sequence_rank):
    if not current_rank or min(current_rank.values()) != 1:
        return [], "first_r7_candidate_not_unique"

    def order(key):
        return sequence_rank[key], current_rank[key]

    eligible = sorted((key for key, rank in sequence_rank.items()
                       if rank <= HEAD_SIZE and key in current_rank), key=order)
    priorities = [order(key) for key in eligible[:HEAD_SIZE + 1]]
    if len(eligible) < HEAD_SIZE or len(priorities) != len(set(priorities)):
        return [], "sequence_head_unresolved"
    selected = eligible[:HEAD_SIZE]
    if any(current_rank[key] <= HEAD_SIZE for key in selected):
        return [], "head_agreement"
    if all(current_rank[key] <= SHORTLIST_K for key in selected):
        return [], "candidates_already_shortlisted"
    return selected, "head_disagreement"


def interleaved_priority(current_rank, nominees):
    priority = {key: 1 if rank == 1 else 2 * rank - 1 for key, rank in current_rank.items()}
    for index, key in enumerate(nominees, 1):
        priority[key] = min(priority[key], 2 * index)
    return priority
