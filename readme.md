
### How to reproduce the Figures 4 to 10 (and Figure 12) from the paper *Cutting through the rain: revealing wave height patterns in SWOT data*:

- Clone this repository
- Get the *cutting_through_the_rain_s1_wv_swot_colocs.csv* file on SEANOE from the *Match-up database of Sentinel-1 wave mode and SWOT KaRIn: wave heights and other parameters* database.
- Copy it in your working directory
- Launch the notebook *cutting_through_the_rain.ipynb* (but just skip the cells "Figure 1", "Figure 2", "Figure 3" and "Figure 11")

### How to reproduce Figures 1, 2, 3 and 11:

- Same steps as above
- If you have access to Datarmor, this is straightforward and everything should work (the code is designed to automatically reach for SWOT as well as IMERG files associated to the case studies of the Kuroshio (Fig. 1), Tahiti (Fig. 2 & 3) and Kerguelen storm (Fig. 11))
- If you dont, just download the corresponding tracks on Aviso, copy them in your working directory and change the path in the corresponding cells. You'll also have to do this for IMERG. As everything is stored nicely on Datarmor, maybe asking for access is the easiest solution for you :) 

### How to reproduce Figure 13:

- Ask Inès Larroche: ines.larroche@amphitrite.fr



=======================


# Installation

## Clone the repo into your current working directory

```bash
git clone https://github.com/Matu-29/cutting_through_the_rain
cd cutting_through_the_rain
```

## Create the environment from the YAML file

```bash
conda env create -f env_cutting_through_the_rain.yaml
```

## Register it as a JupyterLab kernel

```bash
conda activate env_cutting_through_the_rain
python -m ipykernel install --user \
  --name env_cutting_through_the_rain \
  --display-name "Python (env_cutting_through_the_rain)"
```

Restart JupyterLab, then select **Python (env_cutting_through_the_rain)** as the notebook kernel.