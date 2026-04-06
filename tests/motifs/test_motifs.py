from src.drosopyla import neighbors, MedianStringMotifSearcher, GreedyMotifSearcher, SimpleMotifSearcher, RandomizedMotifSearcher
from src.drosopyla import DNASequence, RNASequence, Protein

def test_neighbors():
	dna_sequence = DNASequence("ACG")
	delta = 1
	
	dna_neighbors = neighbors(dna_sequence, delta)
	true_dna_neighbors = [DNASequence(dna) for dna in "CCG TCG GCG AAG ATG AGG ACA ACC ACT ACG".split()]
	
	dna_neighbors.sort(key= lambda x : x.string())
	true_dna_neighbors.sort(key= lambda x : x.string())
	
	assert type(dna_neighbors) is list, "The data type of the returned DNA neighbors is not list!"
	assert all([type(dna) is DNASequence for dna in dna_neighbors]), "The data type of the members of the returned list is not DNASequence!"
	assert dna_neighbors == true_dna_neighbors, "The found DNA neighbors are not correct!"
	
	rna_sequence = RNASequence("ACG")
	delta = 1
	
	rna_neighbors = neighbors(rna_sequence, delta)
	true_rna_neighbors = [RNASequence(dna) for dna in "CCG UCG GCG AAG AUG AGG ACA ACC ACU ACG".split()]
	
	rna_neighbors.sort(key=lambda x: x.string())
	true_rna_neighbors.sort(key=lambda x: x.string())
	
	assert type(rna_neighbors) is list, "The data type of the returned RNA neighbors is not list!"
	assert all([type(rna) is RNASequence for rna in
				rna_neighbors]), "The data type of the members of the returned list is not RNASequence!"
	assert rna_neighbors == true_rna_neighbors, "The found RNA neighbors are not correct!"
	peptide_sequence = Protein("VASILE")
	delta = 1
	
	peptide_neighbors = neighbors(peptide_sequence, delta)
	true_peptide_neighbors = [Protein(peptide) for peptide in "DASILE VASYLE VASISE VASILI VAMILE VASILQ CASILE VAEILE VASIME YASILE VATILE VASMLE VASDLE VAKILE VASITE VASILD VACILE VAPILE VRSILE QASILE VASIVE VAWILE VASILC VASILW VADILE VASIDE VDSILE VASKLE VHSILE VASFLE VASIIE VASNLE VASIFE VPSILE VASINE VASTLE VASIKE VASIYE EASILE VASILA VASILT VAHILE VASICE VAAILE MASILE NASILE VVSILE VAQILE VASILS VASWLE VASILR VNSILE VASIAE VASILN VAFILE VASILP VYSILE VASRLE VASILY VASGLE VASVLE VAIILE VASILL VASILG VASILF VASIEE VLSILE AASILE VAYILE VASIWE HASILE VASELE VANILE VASILH VASIHE VASALE VMSILE VSSILE VQSILE SASILE VTSILE VKSILE VALILE TASILE VGSILE VFSILE KASILE VASQLE VASPLE GASILE RASILE VASILM VASIQE VASILV VASLLE VASIRE VISILE VWSILE VAVILE LASILE VASCLE VCSILE VASSLE VARILE VAGILE FASILE VASIGE PASILE WASILE VASIPE VASHLE VESILE VASILE IASILE VASILK".split()]
	
	peptide_neighbors.sort(key = lambda x : x.string())
	true_peptide_neighbors.sort(key = lambda x : x.string())
	
	assert type(peptide_neighbors) is list, "The data type of the returned Protein neighbors is not list!"
	assert all([type(peptide) is Protein for peptide in
				peptide_neighbors]), "The data type of the members of the returned list is not Protein!"
	assert peptide_neighbors == true_peptide_neighbors, "The found Protein neighbors are not correct!"


def test_median_string_searcher():
	k = 3
	dna_sequences = [DNASequence(dna) for dna in "AAATTGACGCAT GACGACCACGTT CGTCAGCGCCTG GCTGAGCACCGG AGTTCGGGACAG".split()]
	
	median_string_searcher = MedianStringMotifSearcher(k)
	kmers = median_string_searcher.motif_search(dna_sequences)
	
	assert type(kmers) is list, "The returned DNA motifs are not a list!"
	assert all([type(kmer) is str for kmer in kmers]), "The DNA motifs in the list are not strings!"
	assert kmers == ["GAC"], "The found DNA sequences are not correct!"
	
	rna_sequences = [RNASequence(rna) for rna in "AAAUUGACGCAU GACGACCACGUU CGUCAGCGCCUG GCUGAGCACCGG AGUUCGGGACAG".split()]
	kmers = median_string_searcher.motif_search(rna_sequences)
	
	assert type(kmers) is list, "The returned RNA motifs are not a list!"
	assert all([type(kmer) is str for kmer in kmers]), "The RNA motifs in the list are not strings!"
	assert kmers == ["GAC"], "The found RNA sequences are not correct!"
	

def test_greedy_motif_searcher():
	k = 3
	
	dna_sequences = [DNASequence(dna) for dna in "GGCGTTCAGGCA AAGAATCAGTCA CAAGGAGTTCGC CACGTCAATCAC CAATAATATTCG".split()]
	
	greedy_motif_searcher = GreedyMotifSearcher(k)
	motifs = greedy_motif_searcher.motif_search(dna_sequences)
	
	assert type(motifs) is list,  "The returned DNA motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned DNA motifs in the list are not strings!"
	
	greedy_motif_searcher = GreedyMotifSearcher(k, pseudo_counts=True)
	motifs = greedy_motif_searcher.motif_search(dna_sequences)
	
	assert type(motifs) is list, "The returned DNA motifs (with pseudo counts) are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned DNA motifs (with pseudo counts) in the list are not strings!"
	
	rna_sequences = [RNASequence(rna) for rna in
					 "GGCGUUCAGGCA AAGAAUCAGUCA CAAGGAGUUCGC CACGUCAAUCAC CAAUAAUAUUCG".split()]
	
	greedy_motif_searcher = GreedyMotifSearcher(k, alphabet="ACGU")
	motifs = greedy_motif_searcher.motif_search(rna_sequences)
	
	assert type(motifs) is list, "The returned RNA motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned RNA motifs in the list are not strings!"
	
	greedy_motif_searcher = GreedyMotifSearcher(k, alphabet="ACGU", pseudo_counts=True)
	motifs = greedy_motif_searcher.motif_search(rna_sequences)
	
	assert type(motifs) is list, "The returned RNA motifs (with pseudo counts) are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned RNA motifs (with pseudo counts) in the list are not strings!"
	
	protein_sequences = [Protein(peptide) for peptide in "GVQA KNQS QGVR NVNH Q|YS"]
	
	greedy_motif_searcher = GreedyMotifSearcher(k, alphabet="GASPVTCILNDKQEMHFRYW")
	motifs = greedy_motif_searcher.motif_search(protein_sequences)
	
	assert type(motifs) is list, "The returned Protein motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned Protein motifs in the list are not strings!"
	
	greedy_motif_searcher = GreedyMotifSearcher(k, alphabet="GASPVTCILNDKQEMHFRYW", pseudo_counts=True)
	motifs = greedy_motif_searcher.motif_search(protein_sequences)
	
	assert type(motifs) is list, "The returned Protein motifs (with pseudo counts) are not a list!"
	assert all([type(motif) is str for motif in
				motifs]), "The returned Protein motifs (with pseudo counts) in the list are not strings!"


def test_simple_motif_search():
	k, d = 3, 1
	dna_sequences = [DNASequence(dna) for dna in "ATTTGGC TGCCTTA CGGTATC GAAAATT".split()]
	
	simple_motif_searcher = SimpleMotifSearcher(k ,d)
	motifs = simple_motif_searcher.motif_search(dna_sequences)
	
	assert type(motifs) is list, "The returned DNA motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned DNA motifs in the list are not strings!"
	
	rna_sequences = [RNASequence(rna) for rna in "AUUUGGC TGCCUUA CGGUAUC GAAAAUU".split()]
	
	simple_motif_searcher = SimpleMotifSearcher(k, d)
	motifs = simple_motif_searcher.motif_search(rna_sequences)
	
	assert type(motifs) is list, "The returned RNA motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned RNA motifs in the list are not strings!"
	
	protein_sequences = [Protein(peptide) for peptide in "GVQA KNQS QGVR NVNH Q|YS"]
	
	simple_motif_searcher = SimpleMotifSearcher(k, d)
	motifs = simple_motif_searcher.motif_search(protein_sequences)
	
	assert type(motifs) is list, "The returned Protein motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned Protein motifs in the list are not strings!"

def test_randomized_motif_search():
	k = 8
	
	dna_sequences = [DNASequence(dna) for dna in "CGCCCCTCTCGGGGGTGTTCAGTAAACGGCCA GGGCGAGGTATGTGTAAGTGCCAAGGTGCCAG TAGTACCGAGACCGAAAGAAGTATACAGGCGT TAGATCAAGTTTCAGGTGCACGTCGGTGAACC AATCCACCAGCTCCACGTGCAATGTTGGCCTA".split()]
	
	random_motifs_searcher = RandomizedMotifSearcher(k)
	motifs = random_motifs_searcher.motif_search(dna_sequences)
	
	assert type(motifs) is list, "The returned DNA motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned DNA motifs in the list are not strings!"
	
	random_motifs_searcher = RandomizedMotifSearcher(k, pseudo_counts=True)
	motifs = random_motifs_searcher.motif_search(dna_sequences)
	
	assert type(motifs) is list, "The returned DNA motifs (with pseudo counts) are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned DNA motifs (with pseudo counts) in the list are not strings!"
	
	rna_sequences = [dna.get_mrna() for dna in dna_sequences]
	
	random_motifs_searcher = RandomizedMotifSearcher(k, alphabet="ACGU")
	motifs = random_motifs_searcher.motif_search(rna_sequences)
	
	assert type(motifs) is list, "The returned RNA motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned RNA motifs in the list are not strings!"
	
	random_motifs_searcher = RandomizedMotifSearcher(k, alphabet="ACGU", pseudo_counts=True)
	motifs = random_motifs_searcher.motif_search(rna_sequences)
	
	assert type(motifs) is list, "The returned RNA motifs (with pseudo counts) are not a list!"
	assert all([type(motif) is str for motif in
				motifs]), "The returned RNA motifs (with pseudo counts) in the list are not strings!"
	k = 4
	
	peptide_sequences = [rna[:-2].transcribe() for rna in rna_sequences]
	
	random_motifs_searcher = RandomizedMotifSearcher(k, alphabet="GASPVTCILNDKQEMHFRYW|")
	motifs = random_motifs_searcher.motif_search(peptide_sequences)
	
	assert type(motifs) is list, "The returned Protein motifs are not a list!"
	assert all([type(motif) is str for motif in motifs]), "The returned Protein motifs in the list are not strings!"
	
	random_motifs_searcher = RandomizedMotifSearcher(k, alphabet="GASPVTCILNDKQEMHFRYW|", pseudo_counts=True)
	motifs = random_motifs_searcher.motif_search(peptide_sequences)
	
	assert type(motifs) is list, "The returned Protein motifs (with pseudo counts) are not a list!"
	assert all([type(motif) is str for motif in
				motifs]), "The returned Protein motifs (with pseudo counts) in the list are not strings!"
