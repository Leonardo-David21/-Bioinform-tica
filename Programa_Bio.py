
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction, molecular_weight


def analisar_sequencia(sequencia_str):
  # Cria um objeto Seq do Biopython
  dna_seq = Seq(sequencia_str)

  print("=== RELATÓRIO DE ANÁLISE DE DNA ===")
  print(f"Sequência original (DNA): {dna_seq}")
  print(f"Tamanho da sequência: {len(dna_seq)} bases\n")

  # 1. Cálculo do Conteúdo de GC (retorna uma fração de 0 a 1, multiplicamos por 100 para %)
  gc_conteudo = gc_fraction(dna_seq) * 100
  print(f"Conteúdo de GC: {gc_conteudo:.2f}%")

  # 2. Cálculo do Peso Molecular aproximado (g/mol)
  # O parâmetro 'seq_type="DNA"' garante o cálculo correto para ácidos nucleicos
  peso_mol = molecular_weight(dna_seq, seq_type="DNA")
  print(f"Peso Molecular: {peso_mol:.2f} g/mol\n")

  # 3. Transcrição (DNA -> RNA)
  rna_seq = dna_seq.transcribe()
  print(f"Sequência de RNA: {rna_seq}")

  # 4. Tradução (RNA -> Proteína / Aminoácidos)
  # O Biopython traduz diretamente da fita de DNA ou RNA
  try:
    proteina = dna_seq.translate(to_stop=True)
    print(
        f"Proteína gerada (até o primeiro códon de parada): {proteina}"
    )
  except Exception as e:
    print(f"Erro na tradução: {e}")


if __name__ == "__main__":
  # Exemplo de sequência de DNA simulada (começando com códon de início ATG)
  sequencia_exemplo = (
      "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"  # Sequência fictícia para teste
  )
  analisar_sequencia(sequencia_exemplo)
