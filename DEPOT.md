# GravityLink, plan de dépôt

Auteur : Gregory Lombardo. Version de référence : 0.5.

## Ordre recommandé

1. ORCID : créer ou vérifier le compte, y rattacher ensuite GitHub, Zenodo et arXiv.
2. GitHub : créer un dépôt public nommé `gravitylink`, y déposer tout ce dossier.
3. OpenTimestamps : horodater `gravitylink_all_signed.zip` et le PDF v0.5, conserver les fichiers `.ots` avec les originaux exacts.
4. Zenodo : connecter GitHub, activer le dépôt, puis créer une Release GitHub `v0.5`. Zenodo archive la release et attribue un DOI.
5. e-Soleau : seulement en preuve juridique française supplémentaire. Déposer l'archive complète signée. Ce n'est ni un brevet, ni une validation scientifique.
6. arXiv : catégorie principale proposée `gr-qc`, secondaire `hep-th` si le contenu le justifie. Prévoir l'endorsement d'un auteur arXiv établi du domaine.
7. HAL : seulement si une affiliation de recherche peut être indiquée proprement. Ne pas inventer d'affiliation.
8. Software Heritage : archiver le dépôt GitHub public après la release.
9. OSF ou ResearchGate : miroirs de diffusion seulement, pas preuves principales.

## Métadonnées arXiv proposées

Titre : GravityLink: two-boundary formalism, tachyonic field and non-local gravitational link

Auteur : Gregory Lombardo

Catégorie principale : gr-qc

Commentaire : 14 pages, 8 figures, Python simulation included in the public repository. Version 0.5.

Résumé anglais : voir `ABSTRACT_EN.md`.

## Après chaque dépôt

Noter dans le README : DOI Zenodo, identifiant arXiv, URL GitHub, date OpenTimestamps, numéro e-Soleau si déposé. Ne jamais modifier les fichiers horodatés sans créer une nouvelle version et un nouvel horodatage.
