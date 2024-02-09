# Student project template

This is a template comes with the following features:
- publishing your student offer online with a QR-code for the `student_offer.pdf`
- a central platform for all work/documentation/presentation of your students work
- a central platform for you to include preliminary work
- automatic publishing to public/private webpage (requires tasks from the task list below)
- partially automated installation for Ubuntu/Debian (may require updates for additional dependencies - see wiki)
- basic quarto report template
- basic quarto presentation template
- basic quarto project management template
- basic wiki for general intallation tips/guidelines

## Todos before publishing this project

### Gitlab setup
- [ ] fork this template to make your own project. This will be the main project to work with.
- [ ] fork the corresponding template of the `mbd_student` group. This will be the publicly available webpage of the project. Ensure to use the exact same project name for both projects - only the group differs.
- [ ] create an access token (Settings > Access Token > add new token) of the public project in the `mbd_student` groupThe token needs the following scopes to be selected: `api, write_repository`. You can name it e.g. `CI-Bot`. The role can be `Maintainer`.
- [ ] Copy the access token and project name into the `quarto-private.yml` file of the private project under the `mbd_teaching` group:
  ```
    variables:
      PROJECT_NAME: <your_new_project_name>
      ACCESS_TOKEN: <your_new_access_token>
  ```

### Student offer
- [ ] Create a `student_offer.pdf` (`mbd_sciebo/students/ProjectCalls/templates/student_offer_with_qr.docx`) and copy the pdf into `docs/student_offer.pdf`. Make sure to update the QR code as well. Word has a build in function for that.

### Update webpage
- [ ] update the landing page of the project `index.qmd`
- [ ] update `docs/orga/tasklist.qmd`
- [ ] update `docs/orga/organization.qmd`
- [ ] update `docs/orga/milestones.qmd`
- [ ] add/delete the literature in `docs/references.bib`
- [ ] add python requirements into the `requirementes.txt`
- [ ] add any other requirements into the install script `scripts/install.sh`
- [ ] change the contact information in the `_quarto.yml` file

## Todos: improvements template
Please add anything that needs to be changes in this template here, if you do not want to change the template on your own.
- [ ]

