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

### Mandetory
- [ ] fork this template to make your own project. Make sure to use the group `mbd_student`.
- [ ] Create a `student_offer.pdf` (`mbd_sciebo/students/ProjectCalls/templates/student_offer_with_qr.docx`) and copy the pdf into `docs/student_offer.pdf`. Make sure to update the QR code as well. Word has a build in function for that. The link to the new public webpage will be `https://mbd_student.pages.rwth-aachen.de/projects/<your_new_git_repo_name>`, where you need to replace `<your_new_git_repo_name>`.

### Optional
- [ ] Disable *Unique domain* name to simplify the web adrress: *Deploy > Pages > disable Unique domain*.
- [ ] remove the fork relationship. This can be done under *Settings > General > Expand Advanced > Remove fork relationship*. (If you want to create a custom template, I would recommand not removing the fork relationship, so you can still pull changes in case this template improves in the future).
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
- [ ] report: proper title page
- [ ] report template: more structure (e.g. for thesis) - like a latex template

