
def generate_primer_pair(dna_sequence, product_size):

    import re
    bad_primers = {""}
    S = ["G", "C"]

    def gc_content(primer):
        g = primer.count('G')
        c = primer.count('C')
        return (g + c) / len(primer) * 100

    def tm(primer):
        # (2 * (A+T)) + (4 * (G+C))
        a = primer.count('A')
        t = primer.count('T')
        g = primer.count('G')
        c = primer.count('C')
        return (2 * (a + t)) + (4 * (g + c))

    if product_size < 50:
        print("Please supply a product size of at least 50 base pairs.")
        return

    if len(dna_sequence) < 100:
        print("Please supply a DNA sequence of at least 100 base pairs.")
        return

    while True:

        # Forward Primer
        start_index = 0
        while start_index < len(dna_sequence) - product_size - 20:
            primer_F = dna_sequence[start_index:start_index + 20]
            start_index += 1
            if primer_F not in bad_primers \
            and dna_sequence.count(primer_F) == 1 \
            and 40 <= gc_content(primer_F) <= 60 \
            and 56 <= tm(primer_F) <= 62 \
            and not re.search(r"[AT]{4,}", primer_F) \
            and primer_F[0] in S \
            and primer_F[19] in S:
                break
            else:
                bad_primers.add(primer_F)
                continue

        # Reverse Primer    
        start_index = dna_sequence.find(primer_F) + 20 + product_size - 50
        stop_index = start_index + 80
        complement_table = str.maketrans("ATGC", "TACG")
        bottom_strand = dna_sequence.translate(complement_table)
        while start_index < stop_index:
            primer_R = bottom_strand[start_index:start_index + 20]
            start_index += 1
            if primer_R not in bad_primers \
            and bottom_strand.count(primer_R) == 1 \
            and 40 <= gc_content(primer_R) <= 60 \
            and 56 <= tm(primer_R) <= 62 \
            and not re.search(r"[AT]{4,}", primer_R) \
            and primer_R[0] in S \
            and primer_R[19] in S \
            and primer_R.translate(complement_table) != primer_F:
                primer_R = primer_R[::-1]
                break
            else:
                bad_primers.add(primer_R)
                continue
        else:
            print("No valid reverse primer found within the specified range. Please supply an expanded product size.")
            return

        # Pairing
        if abs(tm(primer_F) - tm(primer_R)) <= 2:
            print("Forward primer: " + primer_F)
            print("Reverse primer: " + primer_R)
            break
        else:
            bad_primers.add(primer_F)
            bad_primers.add(primer_R)

    # Annealing temperature
    if tm(primer_F) < tm(primer_R):
        print("Annealing Temperature (Ta): " + str(tm(primer_F) - 4) + " °C")
    else:
        print("Annealing Temperature (Ta): " + str(tm(primer_R) - 4) + " °C")
