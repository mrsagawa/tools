import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO
from matplotlib.colors import ListedColormap
import os

# Função para converter as sequências em uma matriz de índices
def alignment_to_matrix(alignment_file):
    sequences = []
    for record in SeqIO.parse(alignment_file, "fasta"):
        names.append(str(record.id))
        sequences.append(str(record.seq))

    # Validar o alinhamento: todas as sequências devem ter o mesmo tamanho
    seq_length = len(sequences[0])
    if not all(len(seq) == seq_length for seq in sequences):
        raise ValueError("As sequências no alinhamento possuem comprimentos diferentes.")

    # Criar um dicionário para mapear caracteres para números
    unique_chars = set("".join(sequences))
    char_to_index = {char: i for i, char in enumerate(sorted(unique_chars))}

    # Converter sequências para uma matriz numérica
    matrix = np.array([[char_to_index[char] for char in seq] for seq in sequences])
    return matrix, char_to_index

# Função para criar o heatmap
def plot_alignment_heatmap(matrix, char_to_index, output_file):
    color_hex = ['#81ffb4', '#7f01ff', '#01b4ec', '#ffb562', '#ff0905']
    cmap = ListedColormap(color_hex[:len(char_to_index)])

    plt.figure(figsize=(3, 2))
    plt.imshow(matrix, aspect="auto", cmap=cmap, interpolation="nearest")
    
    # Ajustar o eixo y para mostrar as sequências
    plt.yticks(range(matrix.shape[0]), names)
    
    # Adicionar legenda
    #cbar = plt.colorbar()
    #cbar.set_ticks(list(range(len(char_to_index))))
    #cbar.set_ticklabels(list(char_to_index.keys()))
    #plt.xlabel("Posições no alinhamento")
    #plt.ylabel("Sequências")
    plt.title(title)
    
    # Salvar e mostrar o gráfico
    plt.tight_layout()
    plt.savefig(f'mafft_images/svg/{output_file}.svg', dpi=300)
    plt.savefig(f'mafft_images/png/{output_file}.png', dpi=300)
    #plt.show()

# Caminho para o arquivo de alinhamento
alignment_dir = "mafft_images/cluster_mafft"  # Substitua pelo caminho correto
list_msa = os.listdir(alignment_dir)
for file in list_msa:
    
    alignment_file = f'{alignment_dir}/{file}'
    title = file.replace('msa_cluster_', 'Pathogenic Island ')
    names = []
    print(title)
    export_name = f'{title}'

    # Processar o alinhamento e plotar
    try:
        matrix, char_to_index = alignment_to_matrix(alignment_file)
        plot_alignment_heatmap(matrix, char_to_index, export_name)
    except Exception as e:
        print(f"Erro: {e}")
