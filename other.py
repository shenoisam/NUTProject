from collections import Counter
import itertools
import networkx as nx
import matplotlib.pyplot as plt

NUM_TRIALS = 6

def gen_sets(cancer,filename):
    f = open(f"multisets/{cancer}/{filename}.txt")
    data = f.read()
    f.close()
    setlist = {}
    nutsets = []
    nutgenes = []
    othernut = []
    genelists = []
    for d in data.split("\n"):
        z = d.split('|')
        if z[0] != "":
            if z[0] not in setlist.keys():
                setlist[z[0]] = []
            genes = z[1].split(",")
            g2 = [g.strip() for g in genes]
            genelists = genelists + g2
            if 'NUTM1' in g2:
                nutsets.append(z[0])
                nutgenes = nutgenes + g2
            setlist[z[0]].append(g2)

    genelists = list(set(genelists))
    #print(Counter(genelists))
    #print(setlist)
    #print(nutsets)
    #print(Counter(nutgenes))
    n = [setlist[s] for s in nutsets]

    #res = set(itertools.chain.from_iterable(itertools.chain.from_iterable(n))) - set(nutgenes)

    return genelists,setlist

def matrix(genelist):
    genes = {}
    for g in genelist:
        genes[g] = {}
        for g2 in genelist:
            genes[g][g2] = 0
    return genes

def buildGraph(genelists,setlist):
    G = nx.Graph()
    G.add_nodes_from(genelists)

    # Iterate through the sets and add to graph
    for s in setlist.keys():
        s1 = setlist[s]
        for w in s1:
            tp2 = []
            for a in w:
                for b in w:
                    if a!=b:
                        tp2.append((a,b))
                for t in tp2:
                    if G.has_edge(t[0],t[1]):
                        G[t[0]][t[1]]['weight'] = G[t[0]][t[1]]['weight'] + 1
                    else:
                        G.add_edge(t[0],t[1],weight=1)
    return G


def check_coverage(t_genes,matrix_file):
    f = open(matrix_file)
    data = f.read()
    f.close()

    sample_counter = 0
    d = data.split("\n")[1:]
    for temp in d:
        genes = temp.split("\t")[1:]
        kill = False
        for g in genes:
            if g in t_genes and not kill:
                sample_counter = sample_counter+1
                kill = True
    sample_size = (len(d)-1)
    return sample_counter,sample_size

def gen(cancer):

    total_sets = {}
    t_genes = set()
    for i in [3,4,5]:
        for y in [2,3]:
            g, total_sets[f"{i}.{y}"] = gen_sets(cancer,f"{i}.{y}")
            t_genes.update(g)
    m = matrix(genelist=t_genes)

    for t in total_sets.keys():
        for s in total_sets[t].keys():
            s1 = total_sets[t][s]
            for g in s1:
                for g2 in g:
                    for g3 in g:
                        if g2 != g3:
                            m[g2][g3] = m[g2][g3]+1
    return t_genes, total_sets,m


t_genes, total_sets, m = gen("Ewing")
print(t_genes)

#print(check_coverage(t_genes,"matrix/SquamousCell37Clean.md"))

G = nx.Graph()
G.add_nodes_from(list(t_genes))
completed = []
for gene in m.keys():
    for g2 in m[gene].keys():
        #if g2 not in completed:
        if m[gene][g2] > 0:
            G.add_edge(gene,g2,weight=(m[gene][g2]/NUM_TRIALS))

    completed.append(gene)
print(len(t_genes))



def eigangraph(G,cancer):
    ev = nx.eigenvector_centrality(G)

    categories = list(ev.keys())
    values = list(ev.values())

    plt.title(f"EiganVector Centrality In {cancer}")
    plt.bar(categories, values)
    plt.xticks(rotation='vertical')
    plt.show()


def modulegraph(G,title):
    # Define a layout for the nodes
    pos = nx.spring_layout(G, seed=10) # For consistent layout

    # Extract edge widths from the 'weight' attribute
    edge_weights = [G[u][v]['weight'] for u, v in G.edges()]

    # Draw the nodes
    nx.draw_networkx_nodes(G, pos, node_color='skyblue', node_size=700)

    # Draw the edges with widths proportional to their weights
    nx.draw_networkx_edges(G, pos, width=edge_weights, edge_color='gray')

    # Draw node labels
    nx.draw_networkx_labels(G, pos, font_size=10, font_color='black')

    # Add edge labels (optional, showing the weight values)
    edge_labels = nx.get_edge_attributes(G, 'weight')
    #nx.draw_networkx_edge_labels(G, pos, edge_labels=None, font_size=8)

    # Display the plot
    plt.title(title)
    plt.axis('off') # Hide axes
    plt.show()
    #f = open("genenames.txt")
    #original = set(f.read().split('\n'))
    #f.close()

    #print(original - genelist)
#modulegraph(G,"Pancreatic Acinar Cell Carcinoma")
eigangraph(G,"Ewing Sarcoma")