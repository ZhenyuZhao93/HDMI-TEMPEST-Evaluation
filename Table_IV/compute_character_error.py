"""Reference order and minimum-edit CER. Run to recalibrate and reproduce the score files."""

REFERENCE = "α" * 9 + "⊗⊕"
TARGET_ORDER = (
    *(f"upper_{i}" for i in range(1, 5)),
    *(f"strip_1_{i}" for i in range(1, 6)),
    "circled_times", "circled_plus",
)


def edit_counts(reference, hypothesis):
    """Levenshtein edit counts with deterministic diagonal-first traceback."""
    rows, columns = len(reference) + 1, len(hypothesis) + 1
    distance = [[0] * columns for _ in range(rows)]
    for i in range(rows):
        distance[i][0] = i
    for j in range(columns):
        distance[0][j] = j
    for i in range(1, rows):
        for j in range(1, columns):
            distance[i][j] = min(
                distance[i - 1][j - 1] + (reference[i - 1] != hypothesis[j - 1]),
                distance[i - 1][j] + 1,
                distance[i][j - 1] + 1,
            )
    substitutions = deletions = insertions = 0
    i, j = len(reference), len(hypothesis)
    while i or j:
        if i and j:
            change = int(reference[i - 1] != hypothesis[j - 1])
            if distance[i][j] == distance[i - 1][j - 1] + change:
                substitutions += change
                i -= 1
                j -= 1
                continue
        if i and distance[i][j] == distance[i - 1][j] + 1:
            deletions += 1
            i -= 1
        else:
            insertions += 1
            j -= 1
    assert substitutions + deletions + insertions == distance[-1][-1]
    return substitutions, deletions, insertions


if __name__ == "__main__":
    from calibrate_global import calibrate_and_score
    calibrate_and_score()
