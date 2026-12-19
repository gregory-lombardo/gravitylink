# GravityLink

[![DOI](https://zenodo.org/badge/github/1503462938.svg)](https://doi.org/10.5281/zenodo.25425416)

**DOI de la version 0.5 :** [10.5281/zenodo.25425417](https://doi.org/10.5281/zenodo.25425417)

**DOI concept, toutes versions :** [10.5281/zenodo.25425416](https://doi.org/10.5281/zenodo.25425416)

**Dépôt :** https://github.com/gregory-lombardo/gravitylink

**Auteur : Gregory Lombardo**

**ORCID :** [0009-0006-7415-5007](https://orcid.org/0009-0006-7415-5007)

Note de travail et simulation illustrative sur un formalisme à deux bords, un champ tachyonique et un terme de lien gravitationnel non local symétrique en temps.

Statut : hypothèse de recherche. Le texte sépare les résultats établis, les définitions proposées et les prédictions falsifiables.

## Contenu

- `main.tex` : note scientifique en LaTeX
- `simulation.py` : simulation Python reproductible
- `figures/` : figures générées par la simulation
- `results.json` : paramètres et diagnostics numériques
- `requirements.txt` : dépendances Python

## Lancer la simulation

```bash
pip install -r requirements.txt
python simulation.py
```

La simulation produit huit figures :

1. dispersion tachyonique et potentiel en double puits ;
2. condensation unidimensionnelle du champ ;
3. correction gravitationnelle oscillante comparée à une correction de Yukawa ;
4. sélection de chemins à deux bords et distribution de l'extrémité ;
5. noyau explicite de la version 0.2, multiplicateur statique et noyau statique en sinus sous enveloppe ;
6. couplage conforme de la version 0.3, anneaux tachyoniques contre Yukawa condensé, amplitude $\alpha_\Phi=2Z\beta_T^2$ ;
7. carte des paramètres de la version 0.4, ancres de Yukawa publiées converties en bornes sur $\beta_T$, fond condensé ;
8. protocole de laboratoire de la version 0.5, gabarit oscillant contre gabarit de Yukawa, discrimination Monte Carlo.

## Compiler la note

```bash
pdflatex main.tex
pdflatex main.tex
```

## Points ouverts

- Version 0.2 : noyau explicite $\hat K=a\mu^2\exp[-(\Box+\mu^2)^2/M^4]$, conservation du tenseur total par invariance sous difféomorphismes, pôle déplacé $\mu_*$.
- Définir rigoureusement ce noyau en espace courbe lorentzien, prescription $i\varepsilon$ comprise.
- Version 0.3 : couplage conforme $A(T)=\exp(\beta_TT/M_{\mathrm{Pl}})$, amplitude dérivée $\alpha_\Phi=2\beta_T^2Z$, phase $\varphi=\pi$, Yukawa condensé d'amplitude $2\beta_T^2$.
- Version 0.4 : carte $(\lambda_Y,\beta_T)$ du micromètre au Système solaire, enveloppe schématique entre ancres publiées.
- Version 0.5 : protocole au point $\beta_T=0{,}10$, $\lambda_Y=200\,\mu\mathrm{m}$, seuils $\varepsilon$ chiffrés.
- Calculer le transfert géométrique volumique, puis réajuster le gabarit oscillant aux données existantes.
- Décider si la lecture de l'intuition exige un feuilletage temporel en plus du noyau covariant.
- Préenregistrer un protocole de test du biais rétrocausal avec condition de non-signalisation.

## Licence

Code de simulation : licence MIT. Texte du papier, figures et documentation : Creative Commons Attribution 4.0 International (CC BY 4.0). Voir `LICENSE.md`.

Auteur : Gregory Lombardo.
