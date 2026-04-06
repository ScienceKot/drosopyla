import pytest


@pytest.fixture
def dna_list():
	return [
		"TCGGGGGTTTTT",
		"CCGGTGACTTAC",
		"ACGGGGATTTTC",
		"TTGGGGACTTTT",
		"AAGGGGACTTCC",
		"TTGGGGACTTCC",
		"TCGGGGATTCAT",
		"TCGGGGATTCCT",
		"TAGGGGAACTAC",
		"TCGGGTATAACC"
	]


@pytest.fixture
def rna_list():
	return [
		"UCGGGGGUUUUU",
		"CCGGUGACUUAC",
		"ACGGGGAUUUUC",
		"UUGGGGACUUUU",
		"AAGGGGACUUCC",
		"UUGGGGACUUCC",
		"UCGGGGAUUCAU",
		"UCGGGGAUUCCU",
		"UAGGGGAACUAC",
		"UCGGGUAUAACC"
	]


@pytest.fixture
def peptide_list():
	return [
		"SGVF",
		"TVTY",
		"TGIF",
		"KGTF",
		"KGTS",
		"LGTS",
		"SGIH",
		"SGIP",
		"|GNY",
		"SGIT"
	]


@pytest.fixture
def dna_probability_matrix():
	return [
		[0.2, 0.2, 0.0, 0.0, 0.0, 0.0, 0.9, 0.1, 0.1, 0.1, 0.3, 0.0],
		[0.1, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.4, 0.1, 0.2, 0.4, 0.6],
		[0.0, 0.0, 1.0, 1.0, 0.9, 0.9, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0],
		[0.7, 0.2, 0.0, 0.0, 0.1, 0.1, 0.0, 0.5, 0.8, 0.7, 0.3, 0.4]
	]


@pytest.fixture
def peptide_probability_matrix():
	return [
		[0.0, 0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0, 0.3],
		[0.0, 0.9, 0.0, 0.0],
		[0.0, 0.0, 0.0, 0.1],
		[0.0, 0.0, 0.4, 0.0],
		[0.2, 0.0, 0.0, 0.0],
		[0.1, 0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0, 0.0],
		[0.0, 0.0, 0.1, 0.0],
		[0.0, 0.0, 0.0, 0.1],
		[0.0, 0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0, 0.0],
		[0.4, 0.0, 0.0, 0.2],
		[0.2, 0.0, 0.4, 0.1],
		[0.0, 0.1, 0.1, 0.0],
		[0.0, 0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0, 0.2],
		[0.1, 0.0, 0.0, 0.0]
	]


@pytest.fixture
def dna_probability_matrix_():
	return [
		[0.2, 0.2, 0.3, 0.2, 0.3],
		[0.4, 0.3, 0.1, 0.5, 0.1],
		[0.3, 0.3, 0.5, 0.2, 0.4],
		[0.1, 0.2, 0.1, 0.1, 0.2]
	]


@pytest.fixture
def peptide_probability_matrix_():
	return [
		[0.0, 0.0, 0.0],
		[0.0, 0.0, 0.6],
		[0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0],
		[0.2, 0.0, 0.0],
		[0.0, 0.0, 0.2],
		[0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0],
		[0.2, 0.0, 0.0],
		[0.0, 0.0, 0.0],
		[0.0, 0.8, 0.2],
		[0.4, 0.0, 0.0],
		[0.0, 0.2, 0.0],
		[0.0, 0.0, 0.0],
		[0.0, 0.0, 0.0],
		[0.2, 0.0, 0.0],
		[0.0, 0.0, 0.0]
	]