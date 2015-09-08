---
title: What is the SBL ?
author: tdreyfus
layout: page
header:
  image_fullwidth: header_unsplash_12.jpg
  title: Structural Bioinformatics Library
---
**The Structural Bioinformatics Library (SBL)** is a generic **C++** / **Python** library, focusing on models and algorithms for structural bioinformatics.

Its ultimate goal is to provide high level concepts and methods to foster our understanding of the **relationship** between the **structure** and the **function** of macro-molecules and their complexes.

Its design is meant to **accommodate** both the **variety** of molecular geometric models coding the **physical** and **chemical properties** of macro-molecular structures, and the variety of operations undertaken on these models. To accommodate this complexity, software components of the **SBL** are organized into **four categories**:

[Applications][1] : a set of packages for **end-users**, each providing **programs** solving a specific biophysical problem, using inputs of different kinds, yet carrying the same semantic.

[Core][2] : **low-level generic C++** classes implementing algorithms and data structures. Each class is templated by traits classes specifying C++ concepts&#8211;a philosophy e.g. used in the <a HREF="http://www.cgal.org"> Computational Geometry Algorithm Library (CGAL)</a>

[Models][3] : C++ **models** matching the C++ **concepts** required to instantiate classes from Core.

[Modules][4] : a module is a **black box** transforming an input into an output. With modules, an application **workflow** consists of interconnected modules. Modules are C++ classes parameterized by classes from the Core and Models.

The **SBL** runs on most **Unix** systems (Linux and MacOS), and also on **Windows**.

 [1]: http://sbl.inria.fr/doc/group__sbl-applications.html
 [2]: http://sbl.inria.fr/doc/group__sbl-core.html
 [3]: http://sbl.inria.fr/doc/group__sbl-models.html
 [4]: http://sbl.inria.fr/doc/group__sbl-modules.html