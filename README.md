# Quarto project template

This is a template comes with the following features:
- a central platform for 
    - thesis (pdf and web)
    - presentation (revealjs based)
    - code
    - notes
    - documentation
    - project organization
- automatic publishing to public/private webpage (requires tasks from the task list below)
- basic wiki for general intallation tips/guidelines

If you only want some of the features, just 
- delete the folders with the features that you do not want!
- delete the corresponding section in the `_quarto.yml` file


# Usecases
- student projects
- PhD projects
- You only need a component? Just telete the folders with the featues you do not want!

## Todos before publishing this project

### Mandatory
- [ ] fork this template to make your own project. Make sure to use select an appropriate group, e.g. student projects -> `mbd_student`. 
- [ ] your make a first commit/push to trigger the pipeline to generate the webpage

### Optional
- [ ] Disable *Unique domain* name to simplify the web address: *Deploy > Pages > disable Unique domain*.
- [ ] remove the fork relationship. This can be done under *Settings > General > Expand Advanced > Remove fork relationship*. (If you want to create a custom template, **I would recommand not removing the fork relationship**, so you can still pull changes in case this template improves in the future).

### First Steps
- [ ] update the landing page of the project `index.qmd`
- [ ] update `orga/tasklist.qmd`
- [ ] update `orga/organization.qmd`
- [ ] update `orga/milestones.qmd`
- [ ] add/delete the literature in `references.bib`
- [ ] update the conda environment file `environment.yml` and install it as such

    ```
    conda env create -f environment.yml --prefix ./.conda-env    
    ```

- [ ] add any other requirements into the installation script `scripts/install.sh`
- [ ] change the contact information in the `_quarto.yml` file

## FAQ:

### How to build locally?

For the full project, run 
- (Linux): `/scripts/build.sh`



