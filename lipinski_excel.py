import os
os.system('clear')
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import Lipinski


arquivo_entrada = "compostos.xlsx" #Aqui coloca o nome do arquivo
arquivo_saida = "resultado_descritores.xlsx" #O nome do arquivo que será gerado

try:
	df = pd.read_excel(arquivo_entrada)
	print(f"Lendo {len(df)} linhas do arquivo '{arquivo_entrada}'...")
except:
	print(f"ERRO: Não encontrei o arquivo: {arquivo_entrada}'.")
	exit()

def calcular_propriedades(smiles):
	mol = Chem.MolFromSmiles(smiles)
	if mol is None:
		return None
		
	return{
		"MW": Descriptors.MolWt(mol),
		"LogP": Descriptors.MolLogP(mol),
		"HBD": Lipinski.NumHDonors(mol),
		"HBA": Lipinski.NumHAcceptors(mol),
		"TPSA": Descriptors.TPSA(mol),
		"Fsp3": Lipinski.FractionCSP3(mol),
		"Aneis_Aromaticos": Lipinski.NumAromaticRings(mol),
		"RBN": Lipinski.NumRotatableBonds(mol)
    	}

print("Calculando descritores para cada molécula...")

coluna_smiles = "SMILES"

if coluna_smiles not in df.columns:
	print(f"ERRO: A coluna '{coluna_smiles}' não existe no Excel.")
	print(f"Colunas encontradas: {df.columns.tolist()}")
	exit()

# Calcula e cria uma lista de dicionários
resultados = df[coluna_smiles].apply(calcular_propriedades)

# Transforma a lista de dicionários em colunas novas no Pandas
# (Dropna=True remove linhas onde o SMILES falhou)
df_descritores = pd.json_normalize(resultados)

# 5. JUNTAR E SALVAR
# Colamos as colunas novas ao lado das originais
df_final = pd.concat([df, df_descritores], axis=1)

# Salvamos em Excel
df_final.to_excel(arquivo_saida, index=False)

print("-" * 50)
print(f"SUCESSO! Arquivo salvo como: {arquivo_saida}")
print("Abra o arquivo para ver as novas colunas MW, LogP, etc.")
