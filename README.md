# Sekvenční porovnání tRNA syntetáz

Školní projekt (Počítačová chemie VŠCHT Praha), který porovnává primární a sekundární struktury
tyrosyl-tRNA syntetáz (TyrRS) z *E. coli*, *S. cerevisiae* a *H. sapiens*.

## Struktura

```
Data/       sekvence z UniProtKB (P0AGJ9, P36421, P54577) a struktury z PDB (1VBN, 2DLC, 5THL)
Output/
  MSA/                 zarovnání Clustal Omega 1.2.4 a MAFFT 7.511 (L-INS-i), soubory z Jalview
  SecStrucPrediction/  predikce JPred4 (HTML) a NetSurfP-3.0 (JSON, CSV)
  Analyza/             výstupy skriptu (obrázek, textový výstup)
Skripty/    analyza_tyrrs.py, Pipfile, Pipfile.lock
```

## Spuštění

```bash
cd Skripty
pipenv install
pipenv run python analyza_tyrrs.py
```

Skript porovná obě zarovnání, načte predikce, spočítá referenční sekundární strukturu
z PDB (PyDSSP), přesnost predikcí (Q3) a mezidruhovou konzervaci a výsledky uloží do `Output/Analyza`.

## Zdroje dat

- Sekvence: UniProtKB/Swiss-Prot (https://www.uniprot.org)
- Struktury: Protein Data Bank (https://www.rcsb.org)
- Predikce: JPred4 (https://www.compbio.dundee.ac.uk/jpred), NetSurfP-3.0 (https://services.healthtech.dtu.dk)
