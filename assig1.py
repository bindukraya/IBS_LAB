import os

# -----------------------------
# 1️⃣ Read FASTA File
# -----------------------------
def read_fasta(filename):
    sequences = []

    if not os.path.exists(filename):
        print("File not found. Please check the path.")
        return []

    with open(filename, "r") as file:
        seq = ""
        for line in file:
            if line.startswith(">"):
                if seq:
                    sequences.append(seq)
                    seq = ""
            else:
                seq += line.strip()
        if seq:
            sequences.append(seq)

    return sequences


# ✅ Your Windows Path (RAW STRING)
file_path = r"C:\Users\bindu\OneDrive\Documents\Kausi\SEM-4\IBS2\ibs2_lab\sequence.fasta"

dna_sequences = read_fasta(file_path)

if len(dna_sequences) == 0:
    print("No sequences loaded.")
else:
    print("Number of sequences:", len(dna_sequences))
    print("Sequences loaded:")
    print(dna_sequences)



# -----------------------------
# 2️⃣ Helper Functions
# -----------------------------
def hamming_distance(s1, s2):
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))


def score(motifs):
    consensus = ""
    for i in range(len(motifs[0])):
        column = [m[i] for m in motifs]
        consensus += max("ACGT", key=column.count)

    return sum(hamming_distance(m, consensus) for m in motifs)


# -----------------------------
# 3️⃣ Branch and Bound
# -----------------------------
def branch_and_bound(dna, k):
    best_score = float("inf")
    best_motifs = []

    def dfs(level, current):
        nonlocal best_score, best_motifs

        if level == len(dna):
            s = score(current)
            if s < best_score:
                best_score = s
                best_motifs = current[:]
            return

        for i in range(len(dna[level]) - k + 1):
            motif = dna[level][i:i+k]
            current.append(motif)

            if score(current) < best_score:
                dfs(level + 1, current)

            current.pop()

    dfs(0, [])
    return best_motifs, best_score


# -----------------------------
# 4️⃣ Leaderboard Motif Search
# -----------------------------
def leaderboard_motif_search(dna, k, N=5):

    leaderboard = [[dna[0][i:i+k]] for i in range(len(dna[0]) - k + 1)]
    best_motifs = leaderboard[0]
    best_score = score(best_motifs)

    for i in range(1, len(dna)):
        candidates = []

        for motifs in leaderboard:
            for j in range(len(dna[i]) - k + 1):
                candidates.append(motifs + [dna[i][j:j+k]])

        candidates.sort(key=score)
        leaderboard = candidates[:N]

        if score(leaderboard[0]) < best_score:
            best_motifs = leaderboard[0]
            best_score = score(best_motifs)

    return best_motifs, best_score


# -----------------------------
# 5️⃣ Run Algorithms
# -----------------------------
if len(dna_sequences) > 0:

    k = 6

    print("\nRunning Branch and Bound...")
    bb_motifs, bb_score = branch_and_bound(dna_sequences, k)
    print("Branch & Bound Score:", bb_score)

    print("\nRunning Leaderboard...")
    lb_motifs, lb_score = leaderboard_motif_search(dna_sequences, k)
    print("Leaderboard Score:", lb_score)
