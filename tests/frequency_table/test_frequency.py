from src.drosopyla import SimpleFrequencyTable, FrequencyTableWithMismatch, FrequencyTableWithMismatchAndReverseComplements
from src.drosopyla import DNASequence


def test_simple_frequency_table(
        dna_sft_most_common_6,
        dna_sft_dict_freq,
        dna_sft_correct_kmers,
        rna_sft_most_common_6,
        rna_sft_dict_freq,
        rna_sft_correct_kmers,
        peptide_sft_most_common_6,
        peptide_sft_dict_freq,
        peptide_sft_correct_kmers
    ):
    dna = DNASequence("GCTCCTGGGAACATGGAGCTCCTGGGAACATGGACCAAGATCCAAGATAACATGGAATGGTGCCCAAGATAACATGGAGTAGCGTATGGTGCGTAGCGTGTAGCGTATGGTGCAACATGGAGCTCCTGGGGTAGCGTAACATGGAAACATGGAGCTCCTGGGGTAGCGTGCTCCTGGGCCAAGATATGGTGCAACATGGAGTAGCGTGCTCCTGGGGCTCCTGGGGTAGCGTGCTCCTGGGGTAGCGTGCTCCTGGGGCTCCTGGGATGGTGCGTAGCGTGCTCCTGGGAACATGGAGTAGCGTCCAAGATCCAAGATGTAGCGTGCTCCTGGGGCTCCTGGGGTAGCGTAACATGGAGTAGCGTGTAGCGTATGGTGCAACATGGAGTAGCGTCCAAGATCCAAGATGTAGCGTAACATGGAAACATGGAATGGTGCCCAAGATAACATGGACCAAGATAACATGGAGCTCCTGGGATGGTGCCCAAGATGCTCCTGGGGCTCCTGGGCCAAGATGTAGCGTATGGTGCGTAGCGTGTAGCGTAACATGGAAACATGGAATGGTGCGTAGCGTGCTCCTGGGCCAAGATCCAAGATGTAGCGTCCAAGATCCAAGATATGGTGCAACATGGAATGGTGCGCTCCTGGGGTAGCGTGCTCCTGGGAACATGGAGCTCCTGGGATGGTGCGCTCCTGGGCCAAGATGCTCCTGGGATGGTGCGTAGCGTGCTCCTGGGGCTCCTGGGGCTCCTGGGATGGTGCAACATGGAAACATGGAGTAGCGTAACATGGACCAAGAT")
    k = 12

    dna_simple_frequency_table = SimpleFrequencyTable(dna, k)

    assert type(dna_simple_frequency_table.most_common(6)) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for DNA sequences!"
    assert dna_simple_frequency_table.most_common(6) == dna_sft_most_common_6, "The simple frequency table most_common(6) function didn't returned the correct k-mers for DNA sequences!"

    assert type(dna_simple_frequency_table.to_dict()) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for DNA sequences!"
    assert dna_simple_frequency_table.to_dict() == dna_sft_dict_freq, "The frequencies returned by the to_dict() function doesn't match with the correct one  for DNA sequences!"

    assert type(dna_simple_frequency_table["AGCGTGCTCCTG"]) is int, "The value returned by accessing frequencies by keys of existing k-mers should be of type integer  for DNA sequences!"
    assert dna_simple_frequency_table["AAA"] is None, "The value returned by accessing frequencies by keys of non-existing k-mers should be of None  for DNA sequences!"
    assert dna_simple_frequency_table["AGCGTGCTCCTG"] == 9, "The provided frequency for an existing value was returned incorectly  for DNA sequences!"

    assert type(dna_simple_frequency_table.get_most_frequent_kmers()) is list, "The k-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object function should be returned in a list for DNA sequences!"
    assert all([type(dna_simple_frequency_table.get_most_frequent_kmers()[i]) is str for i in
                range(len(dna_simple_frequency_table.get_most_frequent_kmers()))]), "The K-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object are not strings for DNA sequences!"
    assert set(dna_simple_frequency_table.get_most_frequent_kmers()) == set(dna_sft_correct_kmers), "The most-frequent k-mers weren't extracted correctly by the SimpleFrequencyTable object for DNA sequences!"

    rna = dna.get_mrna()
    rna_simple_frequency_table = SimpleFrequencyTable(rna, k)

    assert type(rna_simple_frequency_table.most_common(
        6)) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for RNA sequences!"
    assert rna_simple_frequency_table.most_common(
        6) == rna_sft_most_common_6, "The simple frequency table most_common(6) function didn't returned the correct k-mers for RNA sequences!"

    assert type(
        rna_simple_frequency_table.to_dict()) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for RNA sequences!"
    assert rna_simple_frequency_table.to_dict() == rna_sft_dict_freq, "The frequencies returned by the to_dict() function doesn't match with the correct one  for RNA sequences!"

    assert type(rna_simple_frequency_table[
                    "AGCGUGCUCCUG"]) is int, "The value returned by accessing frequencies by keys of existing k-mers should be of type integer for RNA sequences!"
    assert rna_simple_frequency_table[
               "AAA"] is None, "The value returned by accessing frequencies by keys of non-existing k-mers should be of None for RNA sequences!"
    assert rna_simple_frequency_table[
               "AGCGUGCUCCUG"] == 9, "The provided frequency for an existing value was returned incorrectly for RNA sequences!"

    assert type(
        rna_simple_frequency_table.get_most_frequent_kmers()) is list, "The k-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object function should be returned in a list for RNA sequences!"
    assert all([type(rna_simple_frequency_table.get_most_frequent_kmers()[i]) is str for i in
                range(
                    len(rna_simple_frequency_table.get_most_frequent_kmers()))]), "The K-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object are not strings for RNA sequences!"
    assert set(rna_simple_frequency_table.get_most_frequent_kmers()) == set(
        rna_sft_correct_kmers), "The most-frequent k-mers weren't extracted correctly by the SimpleFrequencyTable object for RNA sequences!"

    peptide = rna[:-2].transcribe()
    k = 4
    
    peptide_simple_frequency_table = SimpleFrequencyTable(peptide, k)
    
    assert type(peptide_simple_frequency_table.most_common(
        6)) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for RNA sequences!"
    assert peptide_simple_frequency_table.most_common(
        6) == peptide_sft_most_common_6, "The simple frequency table most_common(6) function didn't returned the correct k-mers for RNA sequences!"
    
    assert type(
        peptide_simple_frequency_table.to_dict()) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for RNA sequences!"
    assert peptide_simple_frequency_table.to_dict() == peptide_sft_dict_freq, "The frequencies returned by the to_dict() function doesn't match with the correct one  for RNA sequences!"
    
    assert type(peptide_simple_frequency_table[
                    "KIQD"]) is int, "The value returned by accessing frequencies by keys of existing k-mers should be of type integer for RNA sequences!"
    assert peptide_simple_frequency_table[
               "AAA"] is None, "The value returned by accessing frequencies by keys of non-existing k-mers should be of None for RNA sequences!"
    assert peptide_simple_frequency_table[
               "KIQD"] == 5, "The provided frequency for an existing value was returned incorrectly for RNA sequences!"
    
    assert type(
        peptide_simple_frequency_table.get_most_frequent_kmers()) is list, "The k-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object function should be returned in a list for RNA sequences!"
    assert all([type(peptide_simple_frequency_table.get_most_frequent_kmers()[i]) is str for i in
                range(
                    len(peptide_simple_frequency_table.get_most_frequent_kmers()))]), "The K-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object are not strings for RNA sequences!"
    assert set(peptide_simple_frequency_table.get_most_frequent_kmers()) == set(
        peptide_sft_correct_kmers), "The most-frequent k-mers weren't extracted correctly by the SimpleFrequencyTable object for RNA sequences!"


def test_frequency_table_with_mismatch(
    dna_ftwm_most_common_8,
    dna_ftwm_dict_freq,
    dna_ftwm_correct_kmers,
    rna_ftwm_most_common_8,
    rna_ftwm_dict_freq,
    rna_ftwm_correct_kmers,
    pep_ftwm_most_common_12,
    pep_ftwm_dict_freq,
    pep_ftwm_correct_kmers
):
    dna = DNASequence("CCCCAGCTGACCAGCCACTGACCCGTGACCCGCACCAGCCACCCGCAGCTGACCCGCAGCCCGTGACCACCCCCCGCACCACTGACCACCCCCCGCCCCCCCCCTGACCCGCCCCCGCCCCCCCCCCCCCAGCCCGCCGCCGCCCCCCCCCCCCCCCCAGCCACCAGCCCCTGACCCGCCGCCGCCCCCGTGACTGACCAGCTGACTGACTGACTGACCCCCCGTGACTGACTGACTGACCAGCCCCCCGTGACTGACCCGCAGCCCGCCGCCGTGACCCCCCGCACCACTGACCCCTGACTGACCAGCCCGTGACCAGCTGACCCGTGACCCGTGACCCGCAGCCCGCAGCCACTGACCCCCCCTGACCCCCCCTGAC")
    k, d = 7, 3
    
    dna_frequency_table_with_mismatch = FrequencyTableWithMismatch(dna, k, d)
    
    assert type(dna_frequency_table_with_mismatch.most_common(
        8)) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for DNA sequences!"
    assert dna_frequency_table_with_mismatch.most_common(
        8) == dna_ftwm_most_common_8, "The simple frequency table most_common(6) function didn't returned the correct k-mers for DNA sequences!"
    
    assert type(
        dna_frequency_table_with_mismatch.to_dict()) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for DNA sequences!"
    assert dna_frequency_table_with_mismatch.to_dict() == dna_ftwm_dict_freq, "The frequencies returned by the to_dict() function doesn't match with the correct one  for DNA sequences!"
    
    assert type(dna_frequency_table_with_mismatch[
                    "CCCCCCC"]) is int, "The value returned by accessing frequencies by keys of existing k-mers should be of type integer  for DNA sequences!"
    assert dna_frequency_table_with_mismatch[
               "AAA"] is None, "The value returned by accessing frequencies by keys of non-existing k-mers should be of None  for DNA sequences!"
    assert dna_frequency_table_with_mismatch[
               "CCCCCCC"] == 227, "The provided frequency for an existing value was returned incorectly  for DNA sequences!"
    
    assert type(
        dna_frequency_table_with_mismatch.get_most_frequent_kmers()) is list, "The k-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object function should be returned in a list for DNA sequences!"
    assert all([type(dna_frequency_table_with_mismatch.get_most_frequent_kmers()[i]) is str for i in
                range(
                    len(dna_frequency_table_with_mismatch.get_most_frequent_kmers()))]), "The K-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object are not strings for DNA sequences!"
    assert set(dna_frequency_table_with_mismatch.get_most_frequent_kmers()) == set(
        dna_ftwm_correct_kmers), "The most-frequent k-mers weren't extracted correctly by the SimpleFrequencyTable object for DNA sequences!"
    
    rna = dna.get_mrna()
    rna_frequency_table_with_mismatch = FrequencyTableWithMismatch(rna, k, d)
    
    assert type(rna_frequency_table_with_mismatch.most_common(
        8)) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for RNA sequences!"
    assert rna_frequency_table_with_mismatch.most_common(
        8) == rna_ftwm_most_common_8, "The simple frequency table most_common(6) function didn't returned the correct k-mers for RNA sequences!"
    
    assert type(
        rna_frequency_table_with_mismatch.to_dict()) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for RNA sequences!"
    assert rna_frequency_table_with_mismatch.to_dict() == rna_ftwm_dict_freq, "The frequencies returned by the to_dict() function doesn't match with the correct one for RNA sequences!"
    
    assert type(rna_frequency_table_with_mismatch[
                    "CCCCCCC"]) is int, "The value returned by accessing frequencies by keys of existing k-mers should be of type integer for RNA sequences!"
    assert rna_frequency_table_with_mismatch[
               "AAA"] is None, "The value returned by accessing frequencies by keys of non-existing k-mers should be of None for RNA sequences!"
    assert rna_frequency_table_with_mismatch[
               "CCCCCCC"] == 227, "The provided frequency for an existing value was returned incorectly for RNA sequences!"
    
    assert type(
        rna_frequency_table_with_mismatch.get_most_frequent_kmers()) is list, "The k-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object function should be returned in a list for RNA sequences!"
    assert all([type(rna_frequency_table_with_mismatch.get_most_frequent_kmers()[i]) is str for i in
                range(
                    len(rna_frequency_table_with_mismatch.get_most_frequent_kmers()))]), "The K-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object are not strings for RNA sequences!"
    assert set(rna_frequency_table_with_mismatch.get_most_frequent_kmers()) == set(
        rna_ftwm_correct_kmers), "The most-frequent k-mers weren't extracted correctly by the SimpleFrequencyTable object for RNA sequences!"
    
    peptide = rna[:-1].transcribe()
    k, d = 3, 1
    
    peptide_frequency_table_with_mismatch = FrequencyTableWithMismatch(peptide, k, d)
    
    assert type(peptide_frequency_table_with_mismatch.most_common(
        12)) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for RNA sequences!"
    assert peptide_frequency_table_with_mismatch.most_common(
        12) == pep_ftwm_most_common_12, "The simple frequency table most_common(6) function didn't returned the correct k-mers for RNA sequences!"
    
    assert type(
        peptide_frequency_table_with_mismatch.to_dict()) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for RNA sequences!"
    assert peptide_frequency_table_with_mismatch.to_dict() == pep_ftwm_dict_freq, "The frequencies returned by the to_dict() function doesn't match with the correct one for RNA sequences!"
    
    assert type(peptide_frequency_table_with_mismatch[
                    "PPP"]) is int, "The value returned by accessing frequencies by keys of existing k-mers should be of type integer for RNA sequences!"
    assert peptide_frequency_table_with_mismatch[
               "PP"] is None, "The value returned by accessing frequencies by keys of non-existing k-mers should be of None for RNA sequences!"
    assert peptide_frequency_table_with_mismatch[
               "PPP"] == 35, "The provided frequency for an existing value was returned incorectly for RNA sequences!"
    
    assert type(
        peptide_frequency_table_with_mismatch.get_most_frequent_kmers()) is list, "The k-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object function should be returned in a list for RNA sequences!"
    assert all([type(peptide_frequency_table_with_mismatch.get_most_frequent_kmers()[i]) is str for i in
                range(
                    len(peptide_frequency_table_with_mismatch.get_most_frequent_kmers()))]), "The K-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object are not strings for RNA sequences!"
    assert set(peptide_frequency_table_with_mismatch.get_most_frequent_kmers()) == set(
        pep_ftwm_correct_kmers), "The most-frequent k-mers weren't extracted correctly by the SimpleFrequencyTable object for RNA sequences!"
    


def test_frequency_table_with_mismatches_and_reverse_complement(
    dna_ftwmrc_most_common_12,
    dna_ftwmrc_dict_freq,
    dna_ftwmrc_correct_kmers
):
    dna = DNASequence("CCACACGTCGTTTAATCCATTACGTTTAATCATCCGTCACCATTACATTACCACGTCACACCATTACCACATTACCACCACAATCATCTTAATCTTACGTCACCACGTCGTCACGTCACGTCGTCACCAATCCCATTATTAATCCGTCGTTTATTACAATCCGTCACATTACCACCACGTTTACCACCACGTTTACCACCACACATTAATCATCATCCAATCCAATCCATTATTATTA")
    k, d = 5, 2
    
    ftwmrc = FrequencyTableWithMismatchAndReverseComplements(dna, k, d)
    
    assert type(ftwmrc.most_common(
        12)) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for DNA sequences!"
    assert ftwmrc.most_common(
        12) == dna_ftwmrc_most_common_12, "The simple frequency table most_common(6) function didn't returned the correct k-mers for DNA sequences!"
    
    assert type(
        ftwmrc.to_dict()) is dict, "The value returned by the most common function of any frequency table should be of type dictionary for DNA sequences!"
    assert ftwmrc.to_dict() == dna_ftwmrc_dict_freq, "The frequencies returned by the to_dict() function doesn't match with the correct one  for DNA sequences!"
    
    assert type(ftwmrc[
                    "ATCAT"]) is int, "The value returned by accessing frequencies by keys of existing k-mers should be of type integer  for DNA sequences!"
    assert ftwmrc[
               "AAA"] is None, "The value returned by accessing frequencies by keys of non-existing k-mers should be of None  for DNA sequences!"
    assert ftwmrc[
               "ATCAT"] == 97, "The provided frequency for an existing value was returned incorectly  for DNA sequences!"
    
    assert type(
        ftwmrc.get_most_frequent_kmers()) is list, "The k-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object function should be returned in a list for DNA sequences!"
    assert all([type(ftwmrc.get_most_frequent_kmers()[i]) is str for i in
                range(
                    len(ftwmrc.get_most_frequent_kmers()))]), "The K-mers returned by the get_most_frequent_kmers() of the SimpleFrequencyTable object are not strings for DNA sequences!"
    assert set(ftwmrc.get_most_frequent_kmers()) == set(
        dna_ftwmrc_correct_kmers), "The most-frequent k-mers weren't extracted correctly by the SimpleFrequencyTable object for DNA sequences!"

    
    