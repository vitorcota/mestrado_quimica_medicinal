import os
os.system('clear')

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import DataStructs
from rdkit.Chem import Draw
from rdkit.Chem.Draw import SimilarityMaps
from rdkit.Chem.Draw import rdMolDraw2D

mol_ref = Chem.MolFromSmiles('CCO')
mol_alvo = Chem.MolFromSmiles('CCO')
mol_ref = Chem.RemoveHs(mol_ref)
mol_alvo = Chem.RemoveHs(mol_alvo)
#Similaridade de Tanimoto


#Similaridade
#Indice de Tanimoto
fpgen = AllChem.GetMorganGenerator(radius = 2)
fp1 = fpgen.GetSparseCountFingerprint(mol_ref)
fp2 = fpgen.GetSparseCountFingerprint(mol_alvo)
print(f"Indice de Tanimoto é: {DataStructs.TanimotoSimilarity(fp1,fp2)}") #Pode ser .DiceSimilarity ou .TanimotoSimilarity
print(f"Indice de Dice é: {DataStructs.DiceSimilarity(fp1,fp2)}") #Pode ser .DiceSimilarity ou .TanimotoSimilarity

#Mapa de similaridade

# Calculando coordenadas 2d
AllChem.Compute2DCoords(mol_ref)
AllChem.Compute2DCoords(mol_alvo)

def get_fp(mol, atomId):
	return SimilarityMaps.GetMorganFingerprint(mol, atomId, radius=2, fpType='bv')

print("Calculando pesos ...")
pesos_ref = SimilarityMaps.GetAtomicWeightsForFingerprint(mol_alvo, mol_ref, get_fp)
pesos_alvo = SimilarityMaps.GetAtomicWeightsForFingerprint(mol_ref, mol_alvo, get_fp)

print(f"Debug mol ref: {mol_ref.GetNumAtoms()} átomos vs {len(pesos_ref)} pesos")
print(f"Debug mol alvo: {mol_alvo.GetNumAtoms()} átomos vs {len(pesos_alvo)} pesos")

def salvar_mapa_svg(mol, pesos, nome_arquivo):
	print(f"Desenhando {nome_arquivo}...")
	
	if mol.GetNumAtoms () != len(pesos):
		print(f"ERRO DE TAMANHO em {nome_arquivo}: Mol tem {mol.GetNumAtoms()}, Pesos tem {len(pesos)}")
		return
		
	drawer = rdMolDraw2D.MolDraw2DSVG(400,400)
	SimilarityMaps.GetSimilarityMapFromWeights(mol,pesos,draw2d=drawer)
	drawer.FinishDrawing()
	svg_text = drawer.GetDrawingText()
	with open(nome_arquivo, 'w') as f:
		f.write(svg_text)
try:
	salvar_mapa_svg(mol_ref, pesos_ref, "mapa_ref.svg")
	salvar_mapa_svg(mol_alvo, pesos_alvo, "mapa_alvo.svg")
	print("--- Sucesso! Verifique os arquivo .svg na pasta")
except Exception as e:
	print(f"\nErro fatal: {e}")





