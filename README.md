# Virtual screening senolytics
Code for the paper Large-scale machine learning to screen for small-molecule senolytics.

## Clone this repository
You can clone the repository
```
git clone https://github.com/alexisdougha/virtual-screening-senolytics.git
```

## Environment
You can replicate the environment used for the study
```
mamba env create -f experiments_paper.yaml
```

Alternatively you can create an environment with the following packages

| Package            | Version    |
| ------------------ | ---------- |
| Python             | 3.8.18     |
| numpy              | 1.24.4     |
| pandas             | 2.0.3      |
| scikit-learn       | 0.24.1     |

## Predict senolytics with CART
Use the model we share and/or train your own model with ```CART.ipynb```

The best CART model can be found in ```models/CART_model.sav```

## Gil Lab Dataset
You can find the senolytic dataset from the Gil lab in ```data/gil_dataset.csv```

## Citation
If you use the Gil dataset, please cite:

```bibtex
@article{dougha2026large,
  title={Large-Scale Machine Learning to Screen for Small-Molecule Senolytics},
  author={Dougha, Alexis and Gil, Jesus and Ballester, Pedro J},
  journal={Advanced Intelligent Discovery},
  pages={e202600013},
  year={2026},
  publisher={Wiley Online Library}
}
```

```bibtex
@article{guerrero2019cardiac,
  title={Cardiac glycosides are broad-spectrum senolytics},
  author={Guerrero, Ana and Herranz, Nicol{\'a}s and Sun, Bin and Wagner, Verena and Gallage, Suchira and Guiho, Romain and Wolter, Katharina and Pombo, Joaquim and Irvine, Elaine E and Innes, Andrew J and others},
  journal={Nature metabolism},
  volume={1},
  number={11},
  pages={1074--1088},
  year={2019},
  publisher={Nature Publishing Group UK London}
}
```

For the Collins dataset:
```bibtex
@article{wong2023discovering,
  title={Discovering small-molecule senolytics with deep neural networks},
  author={Wong, Felix and Omori, Satotaka and Donghia, Nina M and Zheng, Erica J and Collins, James J},
  journal={Nature aging},
  volume={3},
  number={6},
  pages={734--750},
  year={2023},
  publisher={Nature Publishing Group US New York}
}

```
