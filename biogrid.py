from collections import Counter

f = open("BRCA2.txt")
data = f.read()
clean = data.split("\n")


genes = list()
for c in clean:
  row = c.split("\t")
  if len(row) > 6:
    if row[36] == "Homo sapiens" and row[35] == "Homo sapiens":
       genes.append(row[7])
       genes.append(row[8])

       # Add the synonems
       #a = row[9].split('|')
       #b= row[10].split('|')
       #genes.update(a+b)

f = open("BRCA2genes.txt",'w')
count = Counter(genes)
for gene,c in count.items():
  if c > 1:
    f.write(f"{gene}\n")
f.close()
