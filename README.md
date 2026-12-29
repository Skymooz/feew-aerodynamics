# FEEW | Étude aérodynamique d’un drone à hélice propulsive

**Fast Electric Emergency Wing** · École Polytechnique de Thiès · DIC1 Aérospatiale · 2025–2026

Comment l’empennage horizontal influence-t-il la stabilité longitudinale du drone ? Une fois l’hélice intégrée, dans quelle mesure son souffle modifie-t-il les polaires ?

![Géométrie de référence du drone FEEW sous OpenVSP](01-sans-helice/figures/feew-iso.png)

## 01 · Cellule sans hélice

**Papa Moussa DIENE et Dame DIENG** · [English report](01-sans-helice/report-en.pdf) · [Modèle OpenVSP](01-sans-helice/modeles/FEEW.vsp3)

La méthode des réseaux de tourbillons (VLM) permet de comparer les pentes de portance et de moment avec et sans empennage horizontal. Au centrage étudié, le rapport estime que l’empennage fait passer la marge statique d’environ −44 % à −16 %. Elle reste négative. Le rapport examine aussi les limites du calcul de traînée.

Les figures et le fichier LaTeX accompagnent les PDF. Les noms des figures référencées ont été harmonisés. Les deux courbes de la section avec empennage ont été rattachées aux fichiers portant le suffixe HTP.

## 02 · Conception et intégration de l’hélice

**Papa Moussa DIENE et Henri Benoit Mbaye THIAW** · [English report](02-avec-helice/report-en.pdf) · [Script Python](02-avec-helice/analyse.py)

Variante A, optimisée pour la croisière. Le calcul utilise la théorie de Froude puis la méthode des éléments de pale et de la quantité de mouvement (BEMT). Le souffle de l’hélice est représenté par un disque actuateur dans VSPAERO.

| Grandeur au point de calcul | Valeur |
| --- | ---: |
| Vitesse de croisière | 33 m/s |
| Diamètre de l’hélice bipale | 340 mm |
| Poussée calculée | 15,00 N |
| Puissance idéale | 526,7 W |
| Puissance à l’arbre | 548,1 W |
| Rendement propulsif calculé | 90,3 % |

![Comparaison des polaires VSPAERO](02-avec-helice/figures/comparison-3c-polars.png)

La deuxième étape compare les cas *gliding* et *powered* du même travail d’intégration. Le cas sans poussée de cette série est distinct de la cellule de l’étape 1. Sur la plage de −4° à +8°, la pente de portance varie d’environ 0,1 %. La variation de la pente de moment dépend de la fenêtre de régression. Le rapport ne conclut donc pas à une modification significative de la marge statique due au souffle.

## Reproduire les calculs

Depuis la racine, dans un environnement Python dédié, exécuter les commandes suivantes.

~~~sh
python -m pip install -r requirements.txt
python 02-avec-helice/analyse.py
~~~

Ajouter l’option --show pour afficher les graphiques. Version testée avec Python 3.12. Le script lit les deux fichiers .polar de [donnees](02-avec-helice/donnees/) et écrit trois graphiques et un CSV dans un dossier resultats séparé. Le CSV recalculé a été comparé octet par octet à celui du rendu. Les figures livrées restent intactes.

Les [modèles de la seconde étape](02-avec-helice/modeles/) comprennent la géométrie intégrée, les deux cas VSPAERO et le profil Clark Y. L’exécution Python exploite les polaires existantes. Les simulations OpenVSP et la compilation LaTeX n’ont pas été relancées lors de la préparation du dépôt. Le script fourni diffère de l’annexe du rapport et ne produit pas la figure supplémentaire des écarts.

## Présentation

Ouvrir [index.html](index.html) dans un navigateur pour consulter la page portfolio. Le site utilise uniquement les ressources de ce dossier.

Projet académique encadré par le Dr Birame A. SY. Les résultats sont numériques et restent liés aux hypothèses des modèles. La mise en forme du dépôt et l’adaptation des chemins du script ont été réalisées avec assistance IA.
