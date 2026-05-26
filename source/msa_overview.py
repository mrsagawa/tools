import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO
from matplotlib.colors import ListedColormap

# plot of overview of multiple alignment as Jalview, but here you can change the colors and dimensions of the figure
def alignment_to_matrix(alignment_file):
    sequences = []
    for record in SeqIO.parse(alignment_file, "fasta"):
        sequences.append(str(record.seq))

    # Check if all sequences have the same len
    seq_length = len(sequences[0])
    if not all(len(seq) == seq_length for seq in sequences):
        raise ValueError("As sequências no alinhamento possuem comprimentos diferentes.")

    # Creates a dictionary to store all the bases
    char_to_index = {'-': 0, 'A': 1, 'C': 2, 'G': 3, 'U': 4, 'T':4} 

    # Convert to matrix
    matrix = []
    for seq in sequences:
        temp = []
        for char in seq:
            if char in char_to_index.keys():
                temp.append(char_to_index[char])
            else:
                temp.append(5)
        matrix.append(temp)

    return np.array(matrix), char_to_index

# Here the plot 
def plot_alignment_heatmap(matrix, char_to_index, output_file):
    color_hex = ['#FFFFFF', '#4373E4', '#6DA720', '#F59953', '#E94141', '#000000'] #choose the colors
    cmap = ListedColormap(color_hex[:len(char_to_index)])
    print(cmap)
    plt.figure(figsize=(12, 7))
    plt.imshow(matrix, aspect="auto", cmap=cmap, interpolation="nearest")

    # ticks a cada 100
    plt.xticks(np.arange(0, 1700, 100),
           rotation=45,
           ha='right')
    
    # Salvar e mostrar o gráfico
    plt.tight_layout()
    plt.savefig(f'figures/svg/{output_file}.svg', dpi=300)
    plt.savefig(f'figures/png/{output_file}.png', dpi=300)
    #plt.show()

# path to alignment
alignment_file = "aligned_v2.aln"
export_path = 'msa'

try:
    matrix, char_to_index = alignment_to_matrix(alignment_file)
    plot_alignment_heatmap(matrix, char_to_index, export_path)

except Exception as e:
    print(f"Erro: {e}")