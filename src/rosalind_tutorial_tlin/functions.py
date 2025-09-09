def reverse_complement(s):
    complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
    rev_comp = ""
    for base in s[::-1]:
        rev_comp += complement[base]
    return rev_comp

def fibonacci(n, k):
    if n == 1 or n == 2:
        return 1
    else:
        return fibonacci(n - 1, k) + k * fibonacci(n - 2, k)

def hypoteneuse_of_triangle(x: int, y: int) -> int:
    """Compute the hypotenuse of triangle.
    x: leg of right triangle
    y: leg of right triangle
    :return square of hypotenuse.
    """
    for name, val in [("x", x), ("y", y)]:
        if not type(val) is int:
            raise TypeError(f"{name}: {val} is not an integer.")
        if not val < 1000:
            raise ValueError(f"{name}: {val} is not < 1000.")
        if not val > 0:
            raise ValueError(f"{name}: {val} is not positive.")
    return x**2 + y**2 


def test_hypoteneuse():
    """Test hypoteneuse of triangle"""
    value_errors = [
        (1000, 3), (3, 1000), 
        (1000, 1001), (-1, 1), 
        (-1, -2), (1, 0)]
    type_errors = [
        ("3", 4), (4, "3"), ("3", "4"),
        (3.0, 4.2), (4, 3.0), (2.0, 2), 
        (value_errors, value_errors),
        (2, value_errors), (value_errors, 3)]
    pythagorean_triples = [
        (3, 4, 5**2), (1, 2, 5), (5, 12, 13**2),
        (8,15, 17**2), (2, 2, 8), (7, 24, 25**2)]
    for a, b in type_errors:
        with pytest.raises(TypeError):
            hypoteneuse_of_triangle(a, b)
    for a, b in value_errors:
        with pytest.raises(ValueError):
            hypoteneuse_of_triangle(a, b)
    for a, b, c in pythagorean_triples:
        assert hypoteneuse_of_triangle(a, b) == c

def parse_fasta(fasta_str: str) -> dict[str, str]:
    """Parse a FASTA formatted string into a series of files and their relative sequences
    fasta_str: FASTA formatted string in a .txt file
    return: Dictionary ("sequences") mapping FASTA IDs to their nucleotide sequences ("seq_lines")
    """
    sequences = {}
    for block in fasta_str.strip().split('>'):
        if not block:
            continue
        header, *seq_lines = block.strip().splitlines()
        sequences[header.strip()] = ''.join(seq_lines).strip()
    return sequences

def compute_gc_content(seq):
    """Calculates the GC percentage of a given nucleotide sequence
    seq: Nucleotide sequence as a string
    return: numerical values of GC percentages
    """
    gc = seq.count('G') + seq.count('C')
    return gc / len(seq) * 100 if seq else 0.0

def ham_distance(seq1 : str, seq2 : str) -> int:
    """Compute the Hamming distance between two sequences, given the two sequences are of equal length.
    seq1: first nucleotide sequence as a string
    seq2: second nucleotide sequence as a string
    return: Hamming distance (number of differences in amino acids between the two strings) as an integer
    """
    if len(seq1) != len(seq2):
        raise ValueError("Sequences must be of equal length")
    return sum(c1 != c2 for c1, c2 in zip(seq1, seq2))

def dominant_phenotype_probability(k: int, m: int, n: int) :
    """
    Calculate the probability that two randomly selected organisms will produce
    an offspring with a dominant phenotype.

    k: Number of homozygous dominant individuals
    m: Number of heterozygous individuals
    n: Number of homozygous recessive individuals
    return: Probability of producing an offspring with a dominant phenotype
    """
    total = k + m + n  # Total population size

    # Probabilities of selecting two individuals
    prob_kk = (k / total) * ((k - 1) / (total - 1))
    prob_km = (k / total) * (m / (total - 1)) + (m / total) * (k / (total - 1))
    prob_kn = (k / total) * (n / (total - 1)) + (n / total) * (k / (total - 1))
    prob_mm = (m / total) * ((m - 1) / (total - 1))
    prob_mn = (m / total) * (n / (total - 1)) + (n / total) * (m / (total - 1))
    prob_nn = (n / total) * ((n - 1) / (total - 1))

    # Probabilities of offspring with dominant phenotype
    prob_dominant = (
        prob_kk * 1.0 +  # KK x KK 
        prob_km * 1.0 +  # KK x KM 
        prob_kn * 1.0 +  # KK x NN 
        prob_mm * 0.75 + # KM x KM -> 75% dominant
        prob_mn * 0.5    # KM x NN -> 50% dominant
    )

    return prob_dominant

def translate_rna_to_protein(RNA_string):
    """
    Translate an RNA string into a protein string.

    rna: An RNA string corresponding to a strand of mRNA (length at most 10 kbp).
    return: The protein string encoded by the RNA string.
    """
    protein = ""
    for i in range(0, len(RNA_string), 3): #RNA string is processed in chunks of 3 nucleotides (codons) and then each codon is translated into amino acid
        codon = RNA_string[i:i+3]
        if codon in codon_table:
            amino_acid = codon_table[codon]
            if amino_acid == "Stop":
                break
            protein += amino_acid
    return protein

def substring_locations(s, t, start):
    """
    Find all locations of t as a substring of s.
    s: The main string.
    t: The substring to find.
    start: initializes start position for counting
    return: A short list of 1-based index where t appears in s.
    """
    locations = []
    start = start
    # Continue searching while there are matches
    while start != -1:
        start = s.find(t, start)
        if start != -1:
            locations.append(start + 1)  # Append 1-based index
            start += 1  # Move to the next character to continue searching

    return print(" ".join(map(str, locations))) #remove comma from the list
