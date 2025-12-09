# snIPF_GSE286182

### (1) Start by opening a LINUX terminal or connecting to your organizations HPC system. At the Crick this would look like this:

Open a LINUX terminal on your remote HPC system and start a screen or tmux session so you can disconnect from the HPC system without stopping work on the remote system. If you connecct to a login node, your command may look like this:

```{bash}

ssh -L 8888:localhost:8888 boeings@login.nemo.thecrick.org

or 

ssh -L 8888:localhost:8888 boeings@babs003.nemo.thecrick.org
```

```{bash}
screen
```

An additional screen is added with the `Ctrl-A + C` command. You can switch between screens with `Ctrl-A + "`. To reconnect to an existing screen session, use

```{bash}
screen -d -r
```

Within one of the screen sessions start an interactive session on the HPC system. If your analysis requires a GPU, connect to the GPU partition, otherwise connect to CPUs. 


Example CPU connection at the Crick:
```{bash}
srun --ntasks=1 --cpus-per-task=8 --partition=nint --time=08:00:00 --mem=256G --pty bash
```

Example GPU connection at the Crick:
```{bash}
srun --job-name=G1 --ntasks=1 --time=16:00:00  --partition=vis --nodes=1 --gres=gpu:1 --x11 --pty --mem=200G bash
```

Determine and note the node ID you're on by running
```{bash}
squeue -u <your_username>
```

### (2) Initiating the singularity, R-renv and Python-venv Environments
Open a new screen terminal `Ctrl+A C`. Now we connect to your session on the HPC system. We need to make sure to connect through a distinct port, e.g. 8888. Make sure to have your public ssh key deposited at this path `~/.ssh/id_rsa`. If your filepath is different, adjust accordingly.

```{bash}
ssh -i ~/.ssh/id_rsa -L 8888:localhost:8888 <username>@<node ID>

# Crick example:
ssh -i ~/.ssh/id_rsa -L 8888:localhost:8888 boeings@gl410
```

If you're unsure if port 8888 is available run the optional command below. It will terminate any process that might be running through the 8888 port:

```{bash}
lsof -ti:8888 | xargs kill -9
```

We start by navigating to project directory for this project:
```{bash}
cd /nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182/scripts/snIPF_GSE286182/analyses/Main_Analysis_Scanpy
```

Now we can start the singularity enviroment:
```{bash}
# Invoking the singularity software. This command might vary depending on the host system. 
ml Singularity/3.6.4
```

Option A: CPU environment: Starting the singularity container. Instructions to download it from dockerhub can be found further down. 
```{bash}
singularity shell --cleanenv --bind /nemo:/nemo,/camp:/camp ../../../../envs/r450.python310.ubuntu.22.04.V3.sif
```
Option B: GPU environment: Starting the singularity container. Instructions to download it from dockerhub can be found further down. 
```{bash}
singularity shell --cleanenv --nv --bind  /nemo:/nemo,/camp:/camp ../../../../envs/r450.python310.ubuntu.22.04.V3.sif
```

Next we activate the venv python package manager
```{bash}
source ../../../../envs/single_cell_venv_310/bin/activate
```

In order to use a centralized R-package library, we set the following paths

```{bash}
export RENV_PATHS_LIBRARY=/nemo/stp/babs/working/boeings/package_caches/R/library
export RENV_PATHS_CACHE=/nemo/stp/babs/working/boeings/package_caches/renv/cache/
```
With that the setup of the reproducilbe research environment is complete. At this point we can starty python directly by typing `python`, we can start R directly by typing `R` or we can start a Jupyter Notebook server as outlined in the next session. 

### (3) Starting a Jupyter Notebook server

Now we're ready to start the jupyter notebook server

```{bash}
jupyter notebook --no-browser --port=8888 --ip=127.0.0.1
```

Copy the URL that's displayed in the terminal window and paste it into a webbroswer on your computer. Here is an <b>example</b> what that URL can look like:
`http://127.0.0.1:8888/tree?token=6a671b92eac9d09f28971964ba1751147007844d2a688817`

In your webbrowser, after copying and pasting the URL displayed on the cluster, open the 
`SC25064test.ipynb` file by double-clicking it. To avoid clashes with other users, save the notebook under a new name.

Once you're down with work
* Save your jupyter notebook
* Close the webbrowser window
* Go to the terminal and shut-down the jupyter server using `Ctrl-C`

## Trouble shooting
If the jupyterserver does not start, it might be necessary to install on the cluster, in the venv environment the following packages.

```{}
pip install jupyter notebook jupyterlab
```

If you see something like below, you are likely to have a browser window still open that tries to connect to the jupyter server you've just shut down. 
```
channel 3: open failed: connect failed: Connection refused
channel 3: open failed: connect failed: Connection refused
channel 3: open failed: connect failed: Connection refused
channel 3: open failed: connect failed: Connection refused
channel 3: open failed: connect failed: Connection refused
```

When starting up a new project, we might need to install the jupyter notebook kernel in the renv package environment like so (after starting R in the singularity container).
```{r}
renv::install('IRkernel')
renv::snapshot()
```
This only needs to be done once. 


## Make plots on the cluster
### Create Spartial Gene Plots
For plotting we are going to use this R-script in the repository for now: [temp.xeniumslide.vis.R](https://github.com/FrancisCrickInstitute/SC25064spatial/blob/main/analyses/Main_Analysis/temp.xeniumslide.vis.R)

To use the R-script, move to the Main analysis folder and run all commands there.

`cd /nemo/lab/rouhanif/home/users/boeings/projects/603_spRNAseq_liver_pilot_SC25064spatial/scripts/SC25064spatial/analyses/Main_Analysis`

Start R in the folder so the appropriate renv library collection is activated.
`R`

Use the script to generate Spatial Gene Plots. Outputfiles can be found by default in:
`/nemo/lab/rouhanif/home/users/boeings/projects/603_spRNAseq_liver_pilot_SC25064spatial/html_local/report_figures/`



### Configuring analysis modules to run and initiation of workflow
Open the '_quarto.yml' file in a text editor, and comment out all modules you don't want to run. Then save and close the '_quarto.yml' file.

Start the workflow - as specified by the _quarto.yml file - by running in R:

`quarto::quarto_render()`

Result file and figures can be found in the
`../../../../html_local` folder once the run is completed.

## Running individual chapters of the workflow
### Start R
`R`

### Run one chapter
`rmarkdown::render("14A-heatmaps.qmd", output_dir="../../../../html_local")`


# FAQs
### How do I run several Quarto (.qmd) chunks within an interactive R session so that I have all variables available for trouble shooting or development?
Use ```rmarkdown::render("your.quarto.markdown.qmd", output_dir="../../../../html_local")```

### I'm not on a Crick the Crick's file system - how do I obtain the singularity conatiner?
`ml Singularity/3.6.4`
`singularity pull docker://boeings/r450.ubuntu.22.04.docker.image`






