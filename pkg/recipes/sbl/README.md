
# build the package: 
``` bash
conda build -c sbl -c conda-forge -c biobuilds .
```

# install the package:

In this example, we create a **sbl-demo** environement and then install sbl 
``` bash
conda create -n sbl-demo
conda activate sbl-demo
conda install -c sbl -c conda-forge -c biobuilds sbl
```

