primers.py defines a simple Python function to generate a set of PCR primers, and calculate the annealing temperature

Default parameters:
	Primer length is 20 bp
	Primer GC content between 40-60%
	Primer melting temperature (Tm) is between 56-62 C (estimated by: 2*(A+T) + 4*(G+C))
	First and last nucleotide of the primer is G or C
	The Tm of forward and reverse primers is within 2 C of each other
	Annealing temperature (Ta) is calculated as 4 C below the Tm of the primer (forward or reverse) with the lowest Tm

The function generate_primer_pair takes 2 arguments: dna_sequence, product_size
	dna_sequence is a nucleotide string containing the sequence that you want to amplify (minimum length 100 bp)
	product_size is an integer indicating the desired distance size of your PCR product (minimum size 50); this function will execute a search for primers within 100 bp from your desired product size (+/- 50 bp)

Example usage:
	dna_sequence = "GTATGATAGTGCTATCCCACAATAAGGAATCAGCCAGCCATGAGAATGACCAGTCGCAAAAAAGAGATACTTAGCTACTTTGAACCGGATAACCTCGAATGGGTGACTGGTGAGATTGGTGCGCCGCCGTTCGATGTGTCGGGTGTGGCCTACCTGCTTCATGGCATGGTGTCGTTCGATAAGCGTCACCAGCTCGAATC"
	product_size = 50
	generate_primer_pair(dna_sequence, product_size)

Expected output:
	Forward primer: CAGCCAGCCATGAGAATGAC
	Reverse primer: CACCAATCTCACCAGTCACC
	Annealing Temperature (Ta): 58 °C