import pandas as pd
import matplotlib.pyplot as plt
import glob
import os

# Récupérer tous les fichiers CSV
csv_files = glob.glob("*.csv")

# Créer un dossier pour les images
os.makedirs("plots", exist_ok=True)

for file in csv_files:
    try:
        df = pd.read_csv(file)

        # Vérifier que le format est bon
        if not all(col in df.columns for col in ["step", "S", "E", "I", "R"]):
            continue

        plt.figure()
        plt.plot(df["step"], df["S"], label="S")
        plt.plot(df["step"], df["E"], label="E")
        plt.plot(df["step"], df["I"], label="I")
        plt.plot(df["step"], df["R"], label="R")

        plt.xlabel("Temps (jours)")
        plt.ylabel("Nombre d'individus")
        plt.title(f"Simulation SEIR - {file}")
        plt.legend()

        # Sauvegarde
        output_name = f"plots/{file.replace('.csv', '.png')}"
        plt.savefig(output_name)
        plt.close()

        print(f" Graph généré : {output_name}")

    except Exception as e:
        print(f"Erreur avec {file} : {e}")
        