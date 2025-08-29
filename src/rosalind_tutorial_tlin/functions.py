def reverse_complement(s):
    complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
    rev_comp = ""
    for base in s[::-1]:
        rev_comp += complement[base]
    return rev_comp