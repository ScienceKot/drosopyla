from src.drosopyla import Protein
from src.drosopyla import AMINO_ACID_MASS
from src.drosopyla.spectrum import CyclicSpectrumFactory, LinearSpectrumFactory, LeaderboardCyclicFactory


def test_linear_spectrum():
	peptide = Protein("NQEL")
	
	true_linear_spectrum = [int(spec) for spec in "0 113 114 128 129 242 242 257 370 371 484".split()]
	
	linear_spectrum_factory = LinearSpectrumFactory()
	
	linear_spectrum = linear_spectrum_factory.protein_to_spectrum(peptide)
	assert type(linear_spectrum) is list, "The returned spectrum is not of the correct data type!"
	assert all([type(spec) is int for spec in linear_spectrum]), "The data types of the spectrum are not integer!"
	assert linear_spectrum == true_linear_spectrum, "The obtained spectrum is not correct!"


def test_cyclic_spectrum():
	peptide = Protein("LEQN")
	
	cyclic_spectrum_factory = CyclicSpectrumFactory()
	
	true_spectrum = [int(val) for val in "0 113 114 128 129 227 242 242 257 355 356 370 371 484".split()]
	
	spectrum = cyclic_spectrum_factory.protein_to_spectrum(peptide)
	
	assert type(spectrum) is list, "The returned spectrum is not of the correct data type!"
	assert all([type(spec) is int for spec in spectrum]), "The data types of the spectrum are not integer!"
	assert spectrum == true_spectrum, "The obtained spectrum is not correct!"
	
	spectrum = [int(val) for val in "0 113 128 186 241 299 314 427".split()]
	
	true_peptides = ["WQL", "QWL", "WIQ", "KWI", "KIW", "QWI", "IQW", "KLW", "WIK", "QIW", "QLW", "LQW", "LKW",
					 "WKL", "KWL", "LWK", "IWQ", "WQI", "IKW", "WLK", "WKI", "LWQ", "IWK", "WLQ"]
	true_peptides = [Protein(pep) for pep in true_peptides]
	peptides = cyclic_spectrum_factory.spectrum_to_protein(spectrum)
	
	assert type(peptides) is list, "The returned peptides is not of the correct data type!"
	assert all([type(pep) is Protein for pep in peptides]), "The data types of the spectrum are not of type Protein!"
	assert set(peptides) == set(true_peptides), "The obtained peptides is not correct!"
	
	mass_to_aa = {}
	for aa in AMINO_ACID_MASS:
		if str(AMINO_ACID_MASS[aa]) not in mass_to_aa:
			mass_to_aa[str(AMINO_ACID_MASS[aa])] = []
		mass_to_aa[str(AMINO_ACID_MASS[aa])].append(aa)
	
	for mass in mass_to_aa:
		if len(mass_to_aa[mass]) > 1:
			mass_to_aa[mass] = f"[{''.join(sorted(mass_to_aa[mass]))}]"
		else:
			mass_to_aa[mass] = mass_to_aa[mass][0]
	
	assert all([type(cyclic_spectrum_factory._mass_to_amino_acid(int(mass))) is str for mass in mass_to_aa]) , "The returned amino acids are not strings!"
	assert all([mass_to_aa[mass] == cyclic_spectrum_factory._mass_to_amino_acid(int(mass)) for mass in mass_to_aa]), "The masses of the amino acids residues are not correct!"


def test_cyclic_spectrum_expand_sequences():
	cyclic_spectrum_factory = CyclicSpectrumFactory()
	peptide = "VAS[IL][IL]E[KQ][IL]NG"
	
	correct_sequences = [
		"VASIIEKING",
		"VASIIEKLNG",
		"VASIIEQING",
		"VASIIEQLNG",
		"VASILEKING",
		"VASILEKLNG",
		"VASILEQING",
		"VASILEQLNG",
		"VASLIEKING",
		"VASLIEKLNG",
		"VASLIEQING",
		"VASLIEQLNG",
		"VASLLEKING",
		"VASLLEKLNG",
		"VASLLEQING",
		"VASLLEQLNG"
	]
	obtained_sequences = cyclic_spectrum_factory._expand_sequences(peptide)
	
	assert type(obtained_sequences) is list, "The returned sequences is not a list!"
	assert all([type(seq) is str for seq in obtained_sequences]), "Not all sequences are of type str!"
	assert obtained_sequences == correct_sequences, "The returned sequences is not correct!"


def test_cyclic_spectrum_expand():
	cyclic_spectrum_factory = CyclicSpectrumFactory()
	
	peptides = ["VASILE", "KING"]
	
	correct_peptides = []
	for peptide in peptides:
		for aa in AMINO_ACID_MASS:
			correct_peptides.append(peptide + aa)
	correct_peptides = set([Protein(pep) for pep in correct_peptides])
	
	peptides = [Protein(pep) for pep in peptides]
	
	obtained_peptides = cyclic_spectrum_factory._expand(peptides)
	
	assert type(obtained_peptides) is set, "The returned sequences is not a set!"
	assert all([type(seq) is Protein for seq in obtained_peptides]), "Not all sequences are of type Protein!"
	assert obtained_peptides == correct_peptides, "The returned sequences is not correct!"


def test_cyclic_spectrum_consistent_cyclo_spectrum():
	cyclic_spectrum_factory = CyclicSpectrumFactory()
	
	protein = Protein("VASILE")
	spectrum = [0, 71, 87, 99, 113, 113, 129, 158, 170, 200, 226, 228, 242, 257, 271, 299, 313, 341, 355, 370, 384, 386, 412, 442, 454, 483, 499, 499, 513, 525, 541, 612]
	
	consistent = cyclic_spectrum_factory._consistent_cyclo_spectrum(protein, spectrum)
	
	assert type(consistent) is bool, "The returned value should be of type Bool!"
	assert consistent == True, "The consistent values it not True"
	
	spectrum = [0, 71, 87, 99, 99, 113, 113, 129, 158, 170, 200, 226, 228, 242, 257, 271, 299, 313, 341, 355, 370, 384, 386, 412, 442, 454, 483, 499, 499, 513, 525, 541, 612]
	
	consistent = cyclic_spectrum_factory._consistent_cyclo_spectrum(protein, spectrum)
	
	assert type(consistent) is bool, "The returned value should be of type Bool!"
	assert consistent == False, "The inconsistent values it not False"


def test_cyclic_spectrum_is_consistent():
	cyclic_spectrum_factory = CyclicSpectrumFactory()
	
	protein = Protein("VASILE")
	spectrum = [0, 71, 87, 99, 113, 113, 129, 158, 170, 200, 226, 228, 242, 257, 271, 299, 313, 341, 355, 370, 384, 386,
				412, 442, 454, 483, 499, 499, 513, 525, 541, 612]
	
	consistent = cyclic_spectrum_factory._is_consistent(protein, spectrum)
	
	assert type(consistent) is bool, "The returned value should be of type Bool!"
	assert consistent == True, "The consistent values it not True"
	
	spectrum = [0, 71, 87, 113, 113, 129, 158, 170, 200, 226, 228, 242, 257, 271, 299, 313, 341, 355, 370, 384,
				386, 412, 442, 454, 483, 499, 499, 513, 525, 541, 612]
	
	consistent = cyclic_spectrum_factory._is_consistent(protein, spectrum)
	
	assert type(consistent) is bool, "The returned value should be of type Bool!"
	assert consistent == False, "The inconsistent values it not False"


def test_spectrum_score():
	protein = Protein("NQEL")
	spectrum = [int(spec) for spec in "0 99 113 114 128 227 257 299 355 356 370 371 484".split()]
	
	cyclic_spectrum_factory = CyclicSpectrumFactory()
	
	score = cyclic_spectrum_factory.spectrum_score(protein, spectrum)
	
	assert type(score) is int, "The returned score is not of data type integer!"
	assert score == 11, "The returned score for the spectrum is not correct!"


def test_leaderboard_factory_trim_leaderboard():
	proteins = [Protein(pep) for pep in "LAST ALST TLLT TQAS".split()]
	spectrum = [int(spec) for spec in "0 71 87 101 113 158 184 188 259 271 372".split()]
	N = 2
	
	leaderboard = LeaderboardCyclicFactory(n_highest_scored=N)
	
	leaders = leaderboard.trim_leaderboard(proteins, spectrum)
	
	assert type(leaders) is list, "The returned leaderboard is not of type list!"
	assert all([type(leader) is Protein for leader in leaders]), "The values in the leaderboard are not of type Protein!"
	assert set(leaders) == {Protein("LAST"), Protein("ALST")}, "The returned leaderboard is not correct!"


def possible_rotation(a):
	b = len(a)
	sequence_list = []
	for i in range(b):
		c = a[i:] + a[:i]
		sequence_list.append(c)
	return sequence_list


def test_leaderboard_factory_spectrum_to_protein():
	N = 10
	spectrum = [0, 71, 113, 129, 147, 200, 218, 260, 313, 331, 347, 389, 460]
	
	leaderboard = LeaderboardCyclicFactory(N)
	
	peptides = leaderboard.spectrum_to_protein(spectrum)
	
	assert type(peptides) is list, "The returned list if peptides is not of type list!"
	assert all([type(pep) is Protein for pep in peptides]), "The values in the returned list are not of type Protein!"
	peptides = [pep.string() for pep in peptides]
	
	new_peptides = []
	for peptide in peptides:
		new_peptides.extend(possible_rotation(peptide))
	
	test_peptides = []
	for peptide in {"EAFI", "EAFL"}:
		test_peptides.extend(possible_rotation(peptide))
	
	assert set(new_peptides) == set(test_peptides), "The returned list of peptides is not correct!"
	