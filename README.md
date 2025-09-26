# Drug Similarity Search with RDKit

This project demonstrates how to use RDKit to compute molecular fingerprints and measure structural similarity between a reference compound and a library of molecules.  
I used { Morgan fingerprints } and {Tanimoto similarity} to compare compounds and identify the closest analogues.

---

# Features
 first : i worked on the refernce ( Curcumin in my case) :
  1- converting smiles into mol
  2- Generate Morgan fingerprints (ECFP4)
  3- Convert fingerprints to * NumPy arrays * for analysis.
  4- printing on_bits ( sort , quantity & lenght )

  secondly : i worked on the library 
  1- load the sdf sets of compounds 
  2-  made smiles and fp
  3-  Compute *Tanimoto similarity* between molecules.
  4- Rank and sort molecules by similarity score.
  5- i made Maxmin algorithm for variant compounds 
  6- Export results for further analysis.

---

# code
! pip install rdkit
from rdkit import Chem , DataStructs
from rdkit.Chem import AllChem , Draw , rdFingerprintGenerator
import numpy as np
import pandas as pd  

# ref
smiles = "COC1=C(C=CC(=C1)/C=C/C(=O)CC(=O)/C=C/C2=CC(=C(C=C2)O)OC)O" # curcmin
mol = Chem.MolFromSmiles(smiles)
Draw.MolToImage(mol)

# smiles to morgan ( Generator )
gen = rdFingerprintGenerator.GetMorganGenerator ( radius = 2 , fpSize=2048  )
fp = gen.GetFingerprint ( mol )
print(fp)

# print Explicit BitVector to Bits ( asking for the fingerprints)
print ("list of on bits :", list(fp.GetOnBits()))
print ("list of on bits :", len(fp.GetOnBits()))

print ("list of on bits :", fp.GetNumBits())

# morgan TO array
arr = np.zeros((1 ,))
DataStructs.ConvertToNumpyArray(fp , arr)
print(arr)
