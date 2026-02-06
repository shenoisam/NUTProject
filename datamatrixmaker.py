# Author: Sam Shenoi
# Description: This program takes the data that is outputed by cBioPortal and changes into a format that can be used by Multi-dendrix

from argparse import ArgumentParser

def main(args):
     # Open the output file
     f = open('cbiodata/'+args.filename+'.tsv')
     data = f.read()
     f.close()

     # Get the list of genenames
     g_file = open(args.genes)
     genes = g_file.read().split("\n")
     g_file.close()


     data = data.split("\n")
     header = data[0].split('\t')
     p_names = header[1:]
     gene_dict = {}
     for p in p_names[1:]:
          gene_dict[p] = set()
     for d in data[1:]:
          temp = d.split('\t')
          for i,t in enumerate(temp):
               if t != "" and temp[0] in genes and header[i+2] in gene_dict.keys():
                     gene_dict[header[i+2]].add(temp[0])
     f = open("matrix/"+args.filename + ".md",'w')
     for g in gene_dict.keys():
          f.write(g + '\t' + '\t'.join(list(set(gene_dict[g]))))
          f.write('\n')
     f.close()

def test():
     f = open('cbiodata/HN37Clean.tsv')
     data = f.read()
     f.close()

     header = data.split('\n')[0].split('\t')
     p_names = list(set(header))[1:]


if __name__ == "__main__":
  parser = ArgumentParser()
  parser.add_argument("-f", "--file", dest="filename",
                    help="write report to FILE", metavar="FILE")
  parser.add_argument("-g", "--genes", dest="genes",
                    help="Gene list text file", metavar="FILE")
  args = parser.parse_args()


  main(args)
