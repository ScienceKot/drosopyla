from src.drosopyla import DNASequence
from src.drosopyla import count_pattern_with_mismatch


def test_count_pattern_with_mismatch():
	dna_pattern = DNASequence("AGGAGTT")
	dna_sequence = DNASequence("CCCCCAATCCCTATTTTGCAGGGTAGCTTAGAGTAGGTCTGGCACAGGATGCAACCCGCTCGCAGGCGTTCATCGCCTGTCTGGTCAGAGATAGGCGTGACTAGTAACTCCTACCAAAGTAATGGAAGACTCTCGTTAAAATTGCCCGAAAACCGTGAGACCCAGGTGTCCACTAGACGGCGCCTTACCACGGGAAGCGAAACATCCAAAAGCTTTCCCATATGCGTGCGCGATTGCATAAAATCCCAACGGACTGCACTTCTACGGCATGCCGGGCGGCGGAGAGCGCACAACCGGTTGGAGTCAGGAGTTTCCGAGAGAATGACATTAACCTAGGAAGAGGCGTTTTAGTTTTAGAAGTGTTCACACGCCCCTGTGA")
	d = 2
	
	assert type(count_pattern_with_mismatch(dna_sequence, dna_pattern, d)) is int, "The value returned by the count_pattern_with_mismatch function for DNA sequences should be of type integer!"
	assert count_pattern_with_mismatch(dna_sequence, dna_pattern, d) == 9, "The counted frequency of the DNA pattern with mismatch is incorrect!"
	
	rna_pattern = dna_pattern.get_mrna()
	rna_sequence = dna_sequence.get_mrna()
	
	assert type(count_pattern_with_mismatch(rna_sequence, rna_pattern,
											d)) is int, "The value returned by the count_pattern_with_mismatch function for RNA sequences should be of type integer!"
	assert count_pattern_with_mismatch(rna_sequence, rna_pattern,
									   d) == 9, "The counted frequency of the RNA pattern with mismatch is incorrect!"
	
	peptide_pattern = rna_pattern[:-1].transcribe()
	peptide_sequence = rna_sequence[:-1].transcribe()
	
	assert type(count_pattern_with_mismatch(peptide_sequence, peptide_pattern,
											d)) is int, "The value returned by the count_pattern_with_mismatch function for Peptide sequences should be of type integer!"
	assert count_pattern_with_mismatch(peptide_sequence, peptide_pattern,
									   d) == 125, "The counted frequency of the Peptide pattern with mismatch is incorrect!"
	
	