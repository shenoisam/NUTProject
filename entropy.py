# Author: Sam Shenoi
# Description: This file implements the Entropy analysis described in the Teschendorff et al paper
#  DOI:10.1186/1752-0509-4-104
#
import pandas as pd
import numpy as np
import requests
import pickle
from scipy.stats import pearsonr, wilcoxon, norm
from pathlib import Path
import gzip
from io import StringIO
import random
from scipy.optimize import curve_fit
import math
SAMPLE_VARIANCE_SIZE = 30
import matplotlib.pyplot as plt
import networkx as nx

# Example non-linear model
def model(x, a, b):
    return a/(x**b)

def normal_p_value(d, se, two_sided=True):

    # Get z score
    z_score = (d - 0)/se
    return norm.sf(abs(z_score)) * 2
def transform(x):
    val = 0
    if x > 1:
        val = -1/(math.log(x))
    return val

def transform2(x):
    return x * math.log(x)
class EntropyAnalysis:
    def __init__(self, genefile):
        # Load the list of genes that we are interested in looking at
        with open(genefile, 'r') as file:
            s = file.read()
        self.genes = s.split("\n")
        random.seed()

    def loadpkl(self,pklfile="./my_dataframe.pkl"):
        with open(pklfile, 'rb') as file:
            matrix = pickle.load(file)
        return matrix

    def create_matrix(self, interaction_file="./string_interactions.tsv", pklfile="./my_dataframe.pkl"):
        '''
        Develop a protein interaction matrix using a list of interactions

        :param self: the
        :param interaction_file: the file that contains the list of interactions in a tsv format
        :param pklfile: the file to save the resulting matrix to for faster reloading
        :param load: whether to recreate the matrix or load a previous copy
        '''
        # Create a matrix of genes x genes.
        #   - Assume that they do not interact with each other until proven otherwise
        numpy_matrix = np.zeros((len(self.genes), len(self.genes)))

        # Set the column and row names to the genes
        df = pd.DataFrame(numpy_matrix,
                        columns=self.genes,
                        index=self.genes)

        # Create a PPI network by searching for interactions between genes
        df2 = pd.read_csv(interaction_file, sep='\t')
        for _, row in df2.iterrows():
            if row["experimentally_determined_interaction"] > 0:
                g1 = row["node1"]
                g2 = row["node2"]

                # If there is an interaction, set the PPI network to 1
                if g1 in df.index and g2 in df.columns:
                    df.loc[g1, g2] = 1

        # Remove genes that do not have any interactions
        degrees, buckets = self.assess_degree(df)
        # Get genes with 0 degrees
        remove_genes = buckets[0]

        df2 = df.drop(remove_genes,axis=1)
        final_df = df2.drop(remove_genes)



        self.genes = list(set(self.genes) - set(buckets[0]))


        # Save
        final_df.to_pickle(pklfile)
        return final_df


    def read_rcc_file(self, rcc_path):
        """
        Reads a NanoString RCC file and returns a DataFrame
        with columns: ['Gene', 'Count']
        """
        # RCC files typically have a header block; skip until Code Summary
        if rcc_path.suffix == ".gz":
            opener = gzip.open
            mode = "rt"   # text mode
        else:
            opener = open
            mode = "r"

        with opener(rcc_path, mode) as f:
            lines = f.read()

        summary= lines.split("<Code_Summary>")[1:]
        split_summary = summary[0].split("\n")[1:]

        csv_text = "\n".join(split_summary)
        df = pd.read_csv(StringIO(csv_text))
        return df


    def gene_expression_across_samples(self,rcc_files):
        """
        Returns a list of expression values for a gene across RCC files
        """
        values = {}

        for rcc in rcc_files:
            df = self.read_rcc_file(rcc)
            for i,g in enumerate(self.genes):
                expr = df.loc[df["Name"] == g, "Count"]
                if not expr.empty:
                    if g not in values.keys():
                        values[g] = []
                    values[g].append(expr.values[0])
        return values



    def calculate_pearson(self, expr1,expr2):
        '''
        Calculates the Pearson coefficienct for two sets of expression data
            expr1 - corresponds to expression data of gene1
            expr2 - corresponds to expression data of gene2
        '''
        # Ensure equal length
        min_len = min(len(expr1), len(expr2))
        expr1 = expr1[:min_len]
        expr2 = expr2[:min_len]

        # Pearson correlation
        try:
            r, p = pearsonr(expr1, expr2)
        except:
            r = 0

        return r

    def run(self,rcc_files,matrix,piklame="PPImRNA.pkl"):
        '''
        Run the program to generate an integrated PPI-mRNA network
           input
               rcc_files: List of RCC file names
               pilklame: output file name for the pikled output file
            output
                return: updated PPI-mRNA network matrix file
                - matrix also saved to a file whose name was passed in through pilklame variable
        '''
        expr_dict = self.gene_expression_across_samples(rcc_files)
        failed = []

        # Iterate through the genes, to calculate the pearson coefficience between the expression sets between any two genes
        for i,g in enumerate(matrix.index):
            for y,g2 in enumerate(matrix.index[i:]):

                # Only create the pearson coefficience if there is an entry in our PPI network
                if matrix.loc[g,g2] !=0 and len(expr_dict[g]) > 0 and len(expr_dict[g2]) > 0:
                    pr = self.calculate_pearson(expr_dict[g],expr_dict[g2])
                    # Calculate the weight by getting (pearson + 1)/2
                    weight = (pr + 1)/2
                    matrix.loc[g,g2] = weight

        print(failed)
        sum_matrix = matrix.sum(axis=1)
        df_normalized = matrix.div(sum_matrix, axis=0)
        df_normalized.to_pickle(piklame)
        return df_normalized


    def entropy_of_flux(self,df):
        '''
        Calculate the entropy of flux distrubution for a given gene i
          this is defined as -1/log(degree of i) * sum(stostic coefficient * log(stostic coefficient) )
        '''
        other = df.astype(bool).sum(axis=1).apply(transform)
        result = (df * np.log(df)).sum(axis=1) * other



        return result


    def develop_test(self,matrix,folder, num_permutations=100, reset=False):
        '''
            Develop a test to determine whether the change in entropy seen between two sets of samples is
            significant or due to chance alone

            input
               - folder: the folder containing both the pre and post samples
               - num_permutations: number of permutations to accomplish
               - reset: whether or not you want to reset the sample permutations generated. Defaults to false to speed up run-time
            output

        '''
        # Get the files
        rcc_dir_pre = Path(f"{folder}/pre")   # folder containing RCC files
        rcc_dir_post = Path(f"{folder}/post")

        # Creat a list with all of the files we have collected
        rcc_files_total = list(rcc_dir_pre.glob("*.RCC.gz")) + list(rcc_dir_post.glob("*.RCC.gz"))


        sample_size = len(rcc_files_total) // 2
        print(sample_size)


        # Get the degrees for each node, they should be the same for both the pre and post
        #  since the come from the same PPI.
        degrees, buckets = self.assess_degree(matrix)


        sampleing_variance_buckets = {}
        for i in range(0,num_permutations):
            # For each permutation get a random sample of files, split into two groups
            pre = random.sample(rcc_files_total, sample_size)
            post = list(set(rcc_files_total) - set(pre))

            # Now we need to run the program to develop our null distribution
            pre_filename=f"samplepkls/PPImRNAPre{i}.pkl"
            post_filename=f"samplepkls/PPImRNAPost{i}.pkl"

            # Check to see if we already have exisiting samples run, this way we don't
            #.  need to recreate them
            if reset or not Path(pre_filename).is_file():
                scho_pre =  self.run(pre,matrix ,pre_filename)
            else:
                scho_pre = self.loadpkl(pre_filename)
            if reset or not Path(post_filename).is_file():
                scho_post = self.run(post,matrix, post_filename)
            else:
                scho_post = self.loadpkl(post_filename)
            #print(f"Completed {i}")



            # Now for each bucket, we need to calculate the entropy of flux
            after = e.entropy_of_flux(scho_post)
            before = e.entropy_of_flux(scho_pre)

            diff = after - before

            # For each degree, add the sampling variance to our buckets
            for _,b in enumerate(buckets.keys()):
                sampling_variance = np.var(diff.loc[buckets[b]], ddof=1)
                if b not in sampleing_variance_buckets.keys():
                    sampleing_variance_buckets[b] = 0
                sampleing_variance_buckets[b] = sampleing_variance_buckets[b] + sampling_variance


        smoothed = [(s,sampleing_variance_buckets[s]/100) for s in sampleing_variance_buckets.keys()]
        x_params = [a[0] for a in smoothed]
        y_params = [a[1] for a in smoothed]
        # Run NLLS
        params, covariance = curve_fit(
            model,
            x_params,
            y_params
        )

        # Now that we have a and b we can calculate the standard error as o(k) = a/k^b
        # We will save this to a file for future use and return to calling program
        f = open("standarderrormeasures.txt",'w')
        f.write(f"{params[0]},{params[1]}\n")
        f.close()
        return params[0],params[1]


    def assess_degree(self,sch_matrix):
        """
        Assess the degree of each node in the matrix. Returns nodes grouped by degree
        and sorted into buckets

        :param sch_matrix: the matrix to be assessed for the degree
        """
        degree = sch_matrix.astype(bool).sum(axis=1)
        # Group nodes with the same degree together
        degrees = degree.groupby(degree).apply(lambda x: list(x.index)).to_dict()

        buckets = {}
        previous_add = False
        left_over = []
        for d in degrees.keys():
            # If this is large enough bucket we can create it by itself
            if len(degrees[d] + left_over) > SAMPLE_VARIANCE_SIZE and not previous_add:
                if d not in buckets.keys():
                    buckets[d] = []
                buckets[d] = degrees[d] + left_over
                left_over = []
            else:
                left_over = left_over + degrees[d]
        return degrees, buckets

    def assess_signficance(self,matrix, df,se_params):
        # Get the degree of each gene
        degree = matrix.astype(bool).sum(axis=1)
        output = {}
        for g in matrix.index:
            se = model(degree[g],se_params[0],se_params[1])

            res = normal_p_value(df[g],se)
            output[g] = {"se":se,"entropy":df[g],"pvalue":res}
        return output

    def graph(self, matrix, diff, p_values, se,imagefolder="./images"):
        degrees, buckets = self.assess_degree(matrix)

        print([model(k,se[0],se[1]) for k in buckets.keys()])

        # Generate a plot with the degree and standard deviation
        plt.plot(buckets.keys(), [model(k,se[0],se[1]) for k in buckets.keys()],'bo')
        plt.xlabel("Degree")
        plt.ylabel("Standard error")
        plt.savefig(f"{imagefolder}/degreevsse.png")

        # Generate a plot with histogram of differential entropy
        plt.hist(diff, bins=5, color='skyblue', edgecolor='black') # 'bins' parameter controls the number of intervals

        # 3. Add labels and a title
        plt.xlabel('Value')
        plt.ylabel('Frequency')
        plt.title('Basic Matplotlib Histogram')

        # 4. Display the plot
        plt.show()

    def graphScho(self,scho_matrix, gene,savefile):
        G =  nx.from_pandas_adjacency(scho_matrix)
        subgraph = nx.ego_graph(G, gene)

        # update edges with edge weights
        weighted = []
        for s in subgraph.edges:
            weighted.append((s[0],s[1],scho_matrix.loc[s[0],s[1]]*10))
        subgraph.add_weighted_edges_from(weighted)



        # Extract edge weights
        weights = [subgraph[u][v]['weight'] for u, v in subgraph.edges()]

        # Layout for node positions
        pos = nx.spring_layout(subgraph)


        # Draw nodes and labels
        nx.draw_networkx_nodes(subgraph, pos, node_size=700)
        nx.draw_networkx_labels(subgraph, pos)

        # Draw edges with width proportional to weight
        nx.draw_networkx_edges(subgraph, pos, width=weights)

        plt.show()





if __name__ == "__main__":
    # Open the file with the genenames that you are looking for
    e = EntropyAnalysis("samples.txt")
    if Path("./my_dataframe.pkl").is_file():
        matrix = e.loadpkl("./my_dataframe.pkl")
    else:
        matrix = e.create_matrix()


    rcc_dir_pre = Path('./GSE253980_RAW/pre')   # folder containing RCC files
    rcc_dir_post = Path('./GSE253980_RAW/post')
    rcc_files = list(rcc_dir_pre.glob("*.RCC.gz"))
    rcc_files_post = list(rcc_dir_post.glob("*.RCC.gz"))

    if Path("./PPImRNAPre.pkl").is_file():
        pre = e.loadpkl("PPImRNAPre.pkl")
    else:
        pre = e.run(rcc_files,matrix ,"PPImRNAPre.pkl")
    if Path("./PPImRNAPost.pkl").is_file():
        post = e.loadpkl("PPImRNAPost.pkl")
    else:
        post = e.run(rcc_files_post,matrix, "PPImRNAPost.pkl")

    e.graphScho(matrix,"AQP1","images/matrixAQP1")
    e.graphScho(pre,"AQP1","images/preAQP1")
    e.graphScho(post,"AQP1","images/postAQP1")

    after = e.entropy_of_flux(post)
    before = e.entropy_of_flux(pre)

    stat, p_value = wilcoxon(before, after)

    print(f"Statistic: {stat}, P-value: {p_value}")
    final = after-before
    print(final["AQP1"])


    a,b=e.develop_test(matrix, "./GSE253980_RAW",num_permutations=100)
    out = e.assess_signficance(matrix,final,(a,b))
    for k in out.keys():
        print(k, end=" ")
        print(out[k])

    #e.graph(matrix, final, None, (pow(5.713674152490403,-3),0.5217739692680473))

