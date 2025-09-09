import pytest
from functions.py import foo


def test_foo():
    assert foo("foo") == "foo"

from functions.py import parse_fasta, compute_gc_content
def test_fasta_gc():
    """Test the FASTA parsing and GC content computation."""
    seqs = parse_fasta(fasta_data)
    gc_results = {seq_id: compute_gc_content(seq) for seq_id, seq in seqs.items()}
    max_id = max(gc_results, key=gc_results.get)
    assert max_id == "Rosalind_5842"
    assert gc_results[max_id] < 50, f"Expected GC content < 50, GC actual content was {gc_results[max_id]}"

from functions.py import ham_distance
def test_ham_distance():
    assert ham_distance("AAAA", "AAAA") == 0
    assert ham_distance("AAAA", "AAAT") == 1
    assert ham_distance("GATTACA", "GACTATA") == 2
    assert ham_distance("GAGCCTACTAACGGGAT", "CATCGTAATGACGGCCT") == 7
    try:
        ham_distance("AAA", "AA")
    except ValueError:
        pass
    else:
        raise AssertionError("Failed length mismatch check")

from functions.py import dominant_phenotype_probability
def test_dominant_phenotype():
    assert dominant_phenotype_probability(2, 2, 2) == 0.783333
    if dominant_phenotype_probability(2, 2, 2) != 0.783333:
        print("Test failed!")
    assert dominant_phenotype_probability(29, 30, 30) == 0.783333
    if dominant_phenotype_probability(29, 30, 30) != 0.7462334:
        print("Test failed!")

from functions.py import translate_rna_to_protein
def test_translate_rna_to_protein():
    RNA_string = "AUGGCCAUGGCGCCCAGAACUGAGAUCAAUAGUACCCGUAUUAACGGGUGA"
    expected_protein = "MAMAPRTEINSTRING"

    # Check if all codons in the RNA string exist in the codon table
    codons = [RNA_string[i:i+3] for i in range(0, len(RNA_string), 3)]
    for codon in codons:
        assert codon in codon_table, f"Codon {codon} not found in codon table"
    #Check that the function translate_rna_to_protein will return the correct protein
    assert translate_rna_to_protein(RNA_string) == expected_protein

from functions.py import substring_locations
def test_substring_locations():
    "Test that checks that the start cannot equal anything but zero, and that for the example dataset,"
    "the function returns 2, 4, and 10"
    assert substring_locations(s, t, 2) == [4, 10]
    s = "GATATATGCATATACTT"
    t = "ATAT"
    expected = [2, 4, 10]
    assert substring_locations(s, t, 0) == expected