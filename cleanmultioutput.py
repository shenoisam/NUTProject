import re
from argparse import ArgumentParser

def gen_file(input_file, output_file):
    set_number = 0
    include_current_set = False

    with open(input_file, "r") as fin, open(output_file, "w") as fout:
        for line in fin:
            line = line.rstrip("\n")
            if not line.strip():
                continue

            cols = line.split("\t")

            gene_set = cols[-2].strip()
            if gene_set.lower() == "gene set":
                continue

            p_value = cols[2].strip()

            # New set starts when a P-value appears
            if p_value:
                # Extract numeric value from strings like "P<0.01"
                match = re.search(r"([\d.]+)", p_value)
                numeric_p = float(match.group(1)) if match else None


                include_current_set = numeric_p is not None and numeric_p <= 0.05
                if include_current_set:
                    set_number += 1

            if not include_current_set:
                continue

            genes = ", ".join(g.strip() for g in gene_set.split(","))
            fout.write(f"Set{set_number}|{genes}\n")

    print("Finished writing filtered gene sets.")

if __name__ == "__main__":
  parser = ArgumentParser()
  parser.add_argument("-i", "--inputfile", dest="inputfilename",
                    help="Input filenamme", metavar="FILE")
  parser.add_argument("-o", "--outputfile", dest="outputfilename",
                    help="Output filename", metavar="FILE")
  args = parser.parse_args()
  gen_file(args.inputfilename, args.outputfilename)

