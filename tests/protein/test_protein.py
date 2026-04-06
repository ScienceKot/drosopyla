from src.drosopyla import Protein, RNASequence, DNASequence
from src.drosopyla import ProteinToRNA, ProteinEncodingRegionFinder

def test_protein_to_rna(
	baxL_rnas
):
	peptide = Protein("MIKSDQET")
	
	protein_to_rna = ProteinToRNA()
	
	rnas = protein_to_rna.create(peptide)
	
	baxL_rnas = [RNASequence(rna) for rna in baxL_rnas]
	
	assert type(rnas) is list, "The returned elements are not a list!"
	assert all([type(rna) is RNASequence for rna in rnas]), "The returned data type isn't RNASequence!"
	assert set(rnas) == set(baxL_rnas), "The returned rna sequences are not correct!"


def test_perf(
	e_coli_k12_genome
):
	peptide = Protein("MIKSDQET")
	
	perf = ProteinEncodingRegionFinder()
	regions = perf.find(e_coli_k12_genome, peptide)
	
	assert type(regions) is list, "The returned regions are not a list!"
	assert all([type(region) is tuple for region in regions]), "Not all regions are represented as tuples!"
	assert all([len(region) == 2 for region in regions]), "Not all regions are represented by 2 elements!"
	assert all([type(region[0]) is DNASequence for region in regions]), "Not all regions are of type DNAsequence!"
	assert all([region[1] in ["<-", "->"] for region in regions]), "Not all strand indicators in the correct format (<- or ->)!"
	assert regions == [(DNASequence("ATGATTAAATCCGACCAGGAGACC"), "<-")], "The returned regions isn't correct"