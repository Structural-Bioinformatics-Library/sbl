---
title: What is the SBL ?
author: tdreyfus
layout: page
header:
  image_fullwidth: header_unsplash_12.jpg
  title: Structural Bioinformatics Library
---

**The Structural Bioinformatics Library (SBL)** is a generic **C++** / **Python** library, providing 
models and algorithms for structural bioinformatics,  so as to  foster our understanding of the **relationship** between the **structure** and the **function** of macro-molecules and their complexes.

Its  design **accommodates** various molecular geometric models coding the **physical** and **chemical properties** of macro-molecular structures, and the variety of operations undertaken on these models. 

Software components of the **SBL** are organized into **four categories**:

[Applications][1] : packages for **end-users**, providing **programs** targetting specific biophysical problems.

[Core][2] : **low-level generic C++** classes for algorithms and data structures. 

[Models][3] : C++ **models** matching the C++ **concepts** required to instantiate classes from Core.

[Modules][4] : components used to define the **workflow** of applications. Modules are C++ classes parameterized by classes from the Core and Models.

The **SBL** runs on most **Unix** systems (Linux and MacOS), and also on **Windows**.

 [1]: http://sbl.inria.fr/doc/group__sbl-applications.html
 [2]: http://sbl.inria.fr/doc/group__sbl-core.html
 [3]: http://sbl.inria.fr/doc/group__sbl-models.html
 [4]: http://sbl.inria.fr/doc/group__sbl-core-modules.html