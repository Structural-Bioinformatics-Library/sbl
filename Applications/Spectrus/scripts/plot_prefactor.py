import sys
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def main(path):
    df = pd.read_csv(path)

    sns.lineplot(
            df,
            x = "nb_points",
            y = "score",
            hue = "k"
            )
    plt.show()






if __name__=="__main__":
    if len(sys.argv) == 2:
        path = sys.argv[1]
    else :
        path = "../data/prefactors.csv"

    main(path)
