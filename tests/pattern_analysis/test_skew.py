from src.drosopyla import DNASequence
from src.drosopyla import Skew
import numpy as np


def test_skew():
	dna_seq = open("data/dna_skew.txt", "r").read()[:-1]
	dna_seq = DNASequence(dna_seq)
	
	skew = Skew(dna_seq)
	
	min_value, min_value_locations = skew.get_min_skew()
	
	assert type(min_value) is int, "The returned minimal skew value should be of type integer!"
	assert min_value == -63, "The returned minimal skew value isn't correct!"
	assert type(min_value_locations) is np.ndarray, "The returned index locations of the minimal values should be of type np.array"
	assert type(min_value_locations[0]) is np.int64, "The values in the returned index locations of the minimal values should be of type np.int64"
	assert all(min_value_locations == np.array([17248, 17250])), "The location indexes of the minimal values aren't correct!"