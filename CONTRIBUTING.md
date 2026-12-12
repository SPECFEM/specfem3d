# Contributing to SPECFEM3D Cartesian

*You want to contribute to the SPECFEM3D Cartesian code?*

Great! Let's check out this set of simple guidelines to follow for contributions.

**We welcome any contributions!**
Whether you have a big idea, a small suggestion, a new feature, or a fix that could help, we really appreciate your input.

In return for your time and effort, we're offering you this code as a platform to showcase your work to the computational seismology community.
We truly value your contribution, and so does the entire user community that depends on this package.

By adding your contribution to this package, you’ll increase your chances of being acknowledged, cited, and gaining visibility within the community.



## Contributing as a user

Software needs constant maintaining and updating to keep up with newest hardware and compilers.
You found an issue when running the code? Please consider creating a "*New issue*" on the [SPECFEM3D Cartesian Issues github page](https://github.com/SPECFEM/specfem3d/issues).

Describe the problem as detailed as possible to help us reproduce the error. You can also attach console outputs from the executables to make it easier for debugging. Feel free to add an appropriate label to highlight the issue by checking out "*Labels*" on the right side of the page. Once done, click the button "*Submit new issue*".

Catching bugs is always welcome, many thanks to you for improving the code!



## Contributing as a developer

*You have a new feature, bug fix, or other modification you want to contribute to the code?*

In this case, consider submitting a *"Pull request"* to the **devel branch** of our github code repository.

This will require a few steps to setup your own github fork and be able to create a PR to the official devel version of the SPECFEM3D Cartesian code (**note that only Pull requests towards devel are accepted**). The most basic setup looks the following:

#### 1. Create your fork of the repository:
Go to the main [SPECFEM3D Cartesian github repository](https://github.com/SPECFEM/specfem3d) and click the "*Fork*" button at the top of the page. This will create a copy of the SPECFEM3D repository in your personal GitHub account.

#### 2. Clone your fork to your local workstation/laptop:
```
git clone --recursive --branch devel https://github.com/<your-github-account-name>/specfem3d.git
```
Once you change into your local folder `cd specfem3d/`, all git commands will be recognized.
Now, add the remote address of the SPECFEM3D Cartesian repository:
```
git remote add upstream https://github.com/SPECFEM/specfem3d.git
```
With `git remote -v`, you should see now an output like:
```
origin  https://github.com/<your-github-account-name>/specfem3d.git (fetch)
origin  https://github.com/<your-github-account-name>/specfem3d.git (push)
upstream  https://github.com/SPECFEM/specfem3d.git (fetch)
upstream  https://github.com/SPECFEM/specfem3d.git (push)
```
Please make sure that your local version is up-to-date with the upstream version. To so, you can either call
```
git pull upstream devel
```
or
```
git fetch upstream
git rebase --interactive upstream/devel
```

#### 3. Apply your modifications to your local code and commit your changes:
Check first the status of the files, and/or differences applied before committing, by typing
```
git status
```
and
```
git diff
```
Then, create the commit with a short descriptive message by
```
git commit -m "<my-commit-description-message>"
```
Remember that it is good practice to have small commits with a single purpose.

#### 4. Push your modifications to your github repository:
```
git push
```
or more explicit
```
git push origin devel
```

#### 5. Open a new "*Pull request*" on the github website:
Go to your personal github repository website, and possibly click on the branch button to change to the **devel** branch.
Github might already recognize that you have new changes uploaded, sees that your branch is "*ahead of SPECFEM:devel*" and provides you with the option to "*Contribute*" by clicking on the "*Open pull request*" button.<br>

In the "*Open a pull request*" page, double-check that the base repository is: **SPECFEM/specfem3d, base: devel**. The head repository should be your personal fork with "*compare: devel*". Write an appropriate title and add more descriptions to your pull request in the "*Leave a comment*" section. Finally, click the "*Create pull request*" button.

#### 6. Final merge:
We'll do the rest by reviewing your code changes, checking if the Github Actions, Travis and Azure checks all look okay. We might follow up with you by commenting on the PR, as you can still fix smaller issues in the PR by committing them to your github fork version.<br>

Finally, if the are no merge conflicts, the new version still compiles and tests pass, we'll merge your PR into the SPECFEM3D Cartesian devel version - **with big thanks to you from the maintainers and the whole community!**


### Further informations

More detailed developer informations and instructions for how to contribute to SPECFEM codes are available at:<br>
[https://github.com/SPECFEM/specfem3d/wiki](https://github.com/SPECFEM/specfem3d/wiki).




## Contributing with AI

*Are you using AI in your contribution to this package?*

**We encourage you to do so and submit your contributions**, rather than prohibit it in this package. There are a few things to keep in mind though that are mostly appealing to use your own critical thinking skills:

* *AI tools may be used to assist with the development, testing, documentation, and maintenance of the project.
However, AI does not replace human responsibility: **contributors remain responsible for the correctness, scientific validity, licensing, security, and long-term maintainability** of the code they submit.*

* *AI-generated code, tests, scientific methods, and references must be carefully reviewed and independently validated where appropriate.
Important numerical or scientific changes require scientific validation beyond simply passing software tests.
AI-assisted contributions must follow the same standards as all other contributions, and **substantial use of AI should be disclosed**.*

* *And finally, autonomous AI agents may assist with development, but important changes, merges, and releases must remain under human control.*

In the following, we provide our [AI usage policy](https://github.com/SPECFEM/specfem3d/wiki/) as a 10-point plan.
Some of it is a bit technical, and we also used AI in writing this policy to improve its clarity.
Give it a look before contributing.


### 1. Human responsibility

AI systems are development tools and are not authors, maintainers, reviewers, or scientific authorities. The human contributor submitting a change is responsible for its correctness, scientific validity, reproducibility, security, licensing, performance, and long-term maintainability.

AI-generated material must be reviewed and understood by a human before it is incorporated into the project.

### 2. Scientific correctness

AI-generated code must not be assumed to be scientifically or numerically correct because it compiles or passes existing tests.

Changes affecting mathematical formulations, physical models, numerical methods, discretization, stability, boundary conditions, precision, or parallel numerical behavior require scientific validation appropriate to the change. Where applicable, validation should include analytical solutions, manufactured solutions, convergence studies, independent reference implementations, regression tests, or other appropriate evidence.

AI-generated scientific references, equations, algorithms, and claims must be independently verified against authoritative sources.

### 3. Testing and validation

AI-generated tests are subject to the same review requirements as AI-generated production code. Tests generated from the same reasoning as the implementation should not be considered independent evidence of correctness.

All contributions remain subject to the project's normal testing, review, and validation requirements. AI assistance does not justify weakening tests, numerical tolerances, compiler checks, performance requirements, or other acceptance criteria.

### 4. Code review

AI systems may assist with code review but may not be the sole reviewer or approver of a contribution.

Human review remains mandatory. For scientifically significant changes, review by a person with appropriate scientific or numerical expertise should be obtained.

### 5. Provenance and licensing

Contributors remain responsible for ensuring that AI-assisted code complies with the project's license and contribution requirements. AI systems must not be used to intentionally reproduce proprietary or third-party code without appropriate authorization and licensing.

Where the provenance of generated code is uncertain, the contributor must investigate it before submission.

### 6. Confidential information

Contributions must not contain confidential, proprietary, or otherwise restricted material that is not intended for public release. This includes private research data, non-public source code, and material subject to institutional, collaboration, or publication restrictions.

Contributors are responsible for ensuring that any material incorporated into a contribution can legally and appropriately be made public. The use of AI or other development tools does not change these requirements.

### 7. Disclosure

Routine AI assistance such as code completion, spelling correction, or minor documentation assistance normally does not require disclosure.

Substantial AI involvement should be disclosed in the pull request. This includes substantial code generation, major refactoring, development of numerical algorithms, scientific formulation, performance-critical changes, or autonomous/agentic development.

The disclosure should identify the nature of the AI assistance and, where relevant, the AI tool used.

AI systems must not be listed as authors or co-authors.

### 8. Long-term maintainability

AI-assisted code must conform to the project's coding, architectural, documentation, testing, and maintenance standards.

The project must remain understandable and maintainable without access to the AI system that produced the code. No essential knowledge about the implementation may exist only in an AI interaction.

### 9. AI agents

Autonomous or agentic AI systems may be used only within explicitly defined permissions.

Agents must not independently merge changes into protected branches or publish releases. Permissions should follow the principle of least privilege.

Agents must not modify tests, validation criteria, numerical tolerances, CI configuration, or other safeguards merely to make their own changes pass.

All agent-generated changes remain subject to the same human review and scientific validation requirements as manually generated changes.

### 10. Future AI systems

This policy applies independently of the particular AI technology used, including IDE assistants, chat-based systems, APIs, locally hosted models, autonomous coding agents, repository agents, and future AI development systems.

The SPECFEM project may impose additional restrictions on AI use where required by scientific, security, licensing, or maintenance considerations.
