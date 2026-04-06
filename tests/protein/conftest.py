import pytest
import json
from src.drosopyla import DNASequence

@pytest.fixture
def baxL_rnas():
	return json.load(open(r"C:\Users\ultro\Desktop\BIOTECH\drosopyla\tests\data\baxL_rnas.json", "r"))


@pytest.fixture
def e_coli_k12_genome():
	genome = open(r"C:\Users\ultro\Desktop\BIOTECH\drosopyla\tests\data\E.coli_K-12.txt", "r").readlines()
	genome = "".join([genome_line.replace("\n", "") for genome_line in genome])
	genome = DNASequence(genome)
	return genome