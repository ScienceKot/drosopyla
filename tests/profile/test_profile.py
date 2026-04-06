from src.drosopyla.profile import Profile
import pandas as pd
from pytest import approx
from src.drosopyla import DNASequence, RNASequence, Protein


def test_profile_creation_from_motifs(dna_list, rna_list, peptide_list, dna_probability_matrix, peptide_probability_matrix):
	dna_sequences_list = [DNASequence(dna) for dna in dna_list]
	
	dna_profile = Profile().from_motifs(dna_sequences_list)
	dna_df_profile = pd.DataFrame(
		dna_probability_matrix,
		index=list("ACGT")
	)
	assert dna_profile.df.equals(dna_df_profile), "The resulting DNA profile matrix is not correct"
	
	rna_sequences_list = [RNASequence(rna) for rna in rna_list]
	
	rna_profile = Profile().from_motifs(rna_sequences_list, alphabet="ACGU")
	rna_df_profile = pd.DataFrame(
		dna_probability_matrix,
		index=list("ACGU")
	)
	
	assert rna_profile.df.equals(rna_df_profile), "The resulting RNA profile matrix is not correct"
	
	peptide_sequence_list = [Protein(peptide) for peptide in peptide_list]
	peptide_profile = Profile().from_motifs(peptide_sequence_list, alphabet="ACDEFGHIKLMNPQRSTVWY|")
	
	peptide_df_profile = pd.DataFrame(
		peptide_probability_matrix,
		index=list("ACDEFGHIKLMNPQRSTVWY|")
	)
	
	assert peptide_df_profile.equals(peptide_profile.df), "The resulting Peptide profile matrix is not correct"


def test_profile_creation_from_probability_matrix(dna_probability_matrix, peptide_probability_matrix):
	dna_profile = Profile().from_probability_matrix(dna_probability_matrix)
	dna_df_profile = pd.DataFrame(
		dna_probability_matrix,
		index=list("ACGT")
	)
	assert dna_profile.df.equals(dna_df_profile), "The resulting DNA profile matrix is not correct"
	
	rna_profile = Profile().from_probability_matrix(dna_probability_matrix, alphabet="ACGU")
	rna_df_profile = pd.DataFrame(
		dna_probability_matrix,
		index=list("ACGU")
	)
	assert rna_profile.df.equals(rna_df_profile), "The resulting RNA profile matrix is not correct"
	
	peptide_profile = Profile().from_probability_matrix(peptide_probability_matrix, alphabet="ACDEFGHIKLMNPQRSTVWY|")
	peptide_df_profile = pd.DataFrame(
		peptide_probability_matrix,
		index=list("ACDEFGHIKLMNPQRSTVWY|")
	)
	assert peptide_profile.df.equals(peptide_df_profile), "The resulting RNA profile matrix is not correct"


def test_profile_sequence_probability(dna_probability_matrix, peptide_probability_matrix):
	dna_profile = Profile().from_probability_matrix(dna_probability_matrix)
	
	dna_sequence1 = DNASequence("TCGGGGATTTCC")
	dna_sequence2 = DNASequence("ACGGGGATTACC")
	assert dna_profile.sequence_probability(dna_sequence1) == approx(0.0205753)
	assert dna_profile.sequence_probability(dna_sequence2) == approx(0.000839808)
	
	rna_profile = Profile().from_probability_matrix(dna_probability_matrix, alphabet="ACGU")
	rna_sequence1 = RNASequence("UCGGGGAUUUCC")
	rna_sequence2 = RNASequence("ACGGGGAUUACC")
	assert rna_profile.sequence_probability(rna_sequence1) == approx(0.0205753)
	assert rna_profile.sequence_probability(rna_sequence2) == approx(0.000839808)
	
	peptide_profile = Profile().from_probability_matrix(peptide_probability_matrix, alphabet="ACDEFGHIKLMNPQRSTVWY|")
	peptide_sequence1 = Protein("SGIS")
	peptide_sequence2 = Protein("TGIT")
	assert peptide_profile.sequence_probability(peptide_sequence1) == approx(0.0288)
	assert peptide_profile.sequence_probability(peptide_sequence2) == approx(0.0072)


def test_profile_get_most_probable_motifs(dna_probability_matrix_, peptide_probability_matrix_):
	dna_profile = Profile().from_probability_matrix(dna_probability_matrix_)
	
	dna_sequence = DNASequence("ACCTGTTTATTGCCTAAGTTCCGAACAAACCCAATATAGCCCGAGGGCCT")
	motifs = dna_profile.get_most_probable_motifs(dna_sequence)
	
	assert set(motifs) == {DNASequence("CCGAG")}, "The DNA Profile didn't find the correct motifs."
	
	rna_profile = Profile().from_probability_matrix(dna_probability_matrix_, alphabet="ACGU")
	
	rna_sequence = RNASequence("ACCUGUUUAUUGCCUAAGUUCCGAACAAACCCAAUAUAGCCCGAGGGCCU")
	motifs = rna_profile.get_most_probable_motifs(rna_sequence)
	
	assert set(motifs) == {DNASequence("CCGAG")}, "The RNA Profile didn't find the correct motifs."
	
	peptide_profile = Profile().from_probability_matrix(peptide_probability_matrix_, alphabet="ACDEFGHIKLMNPQRSTVWY|")
	
	peptide_sequence = Protein("RPSRGCSVTGH")
	motifs = peptide_profile.get_most_probable_motifs(peptide_sequence)
	
	assert set(motifs) == {Protein("SRG")}, "The Peptide Profile didn't find the correct motifs."


def test_profile_get_motifs_from_sequences():
	dnas_sequences = ["GGCGTTCAGGCA", "AAGAATCAGTCA", "CAAGGAGTTCGC", "CACGTCAATCAC", "CAATAATATTCG"]
	dnas_sequences = [DNASequence(dna) for dna in dnas_sequences]
	
	dna_motifs = ["GGC", "AAG", "CAA", "CAC", "CAA"]
	dna_motifs = [DNASequence(dna) for dna in dna_motifs]
	
	profile = Profile().from_motifs(dna_motifs, pseudo_counts=True)
	motifs = profile.get_motifs_from_sequences(dnas_sequences)
	motifs = [motif.string() for motif in motifs]
	
	assert set(motifs) == set([dna for dna in "CAA CAA CAG CAG CAG".split()]), "The DNA Profile didn't found all motifs."
	
	rnas_sequences = ["GGCGUUCAGGCA", "AAGAAUCAGUCA", "CAAGGAGUUCGC", "CACGUCAAUCAC", "CAAUAAUAUUCG"]
	rnas_sequences = [RNASequence(rna) for rna in rnas_sequences]
	
	rna_motifs = ["GGC", "AAG", "CAA", "CAC", "CAA"]
	rna_motifs = [RNASequence(rna) for rna in rna_motifs]
	
	profile = Profile().from_motifs(rna_motifs, alphabet="ACGU", pseudo_counts=True)
	motifs = profile.get_motifs_from_sequences(rnas_sequences)
	motifs = [motif.string() for motif in motifs]
	
	assert set(motifs) == set([rna for rna in "CAA CAA CAG CAG CAG".split()]), "The RNA Profile didn't found all motifs."

	peptide_sequences = ["VYDSQGQSHQTEMEDNYRRV", "CKILYPVHRNYNTHEWVEYV", "ILVWSMCDHAWRLHFAHTPE", "SGKGPWQMSGKYNESYCGKV", "FGMPFWKTICAPTFDPSAWP"]
	peptide_sequences = [Protein(peptide) for peptide in peptide_sequences]
	
	peptide_motifs = ["VYD", "CKI", "ILV", "SGK", "FGM"]
	peptide_motifs = [Protein(pep) for pep in peptide_motifs]
	
	profile = Profile().from_motifs(peptide_motifs, alphabet="ACDEFGHIKLMNPQRSTVWY|", pseudo_counts=True)
	motifs = profile.get_motifs_from_sequences(peptide_sequences)
	motifs = [motif.string() for motif in motifs]
	
	assert set(motifs) == set([pep for pep in "CKI FGM ILV CGK VYD".split()]), "The Protein Profile didn't found all motifs."