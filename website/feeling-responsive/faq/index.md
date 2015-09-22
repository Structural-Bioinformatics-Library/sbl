---
title: F.A.Q
author: tdreyfus
layout: page
---

<h3> What is the SBL? </h3>

The SBL is a library targeting three audiences:


**practitioners** : will find programs focusing on specific problems
in computational structural biology, usable without any specific
computer science knowledge. See the [SBL Applications][5] for the list
of applications and programs provided.

**developers** : will find a rich framework of C++ classes, to ease
the development of applications involving complex geometric and/or
topological and/or combinatorial processing. See the [SBL developers
tutorial][6] for the description of the framework and the packages.

**contributors** : will find a rich framework to embed and distribute
novel algorithms. See the [SBL Core][7] and [SBL Models][8] for the
structure of the lib


<h3> What is the license? </h3>

The SBL is free to use for academia and research purposes. The license
is available online [here][3]

<h3> How can I install the SBL? </h3>

CMake is used to compile and install the library, as explained in the
[Installation Guide][4]. The three following commands will compile all
programs and install all the files of the library in standard
locations (root privileges required):

cmake </path/to/root/dir/of/SBL> -DSBL_APPLICATIONS=ON; make; make install

<h3> Why does the compilation fail? </h3>

First, be sure that there is no conflicting installation of another
version of the SBL. Second, check that all required dependencies are
installed (Boost, CGAL, MPFR, GMP and Eigen). If troubles persist,
that is the compilation fails, a bug report is in order through the
[Bugzilla interface][1].

<h3> Where do I find the programs provided? </h3>

The SBL is a generic C++/Python library: the programs are available
after installation and compilation of the library. All programs are
located in the target **bin** directory, as explained in the
[Installation Guide][4]. If the **bin** directory is in a standard
location, or is already added to one's **PATH** environment variable,
the programs should be directly available from any console. If it is
not the case, the **PATH** environment variable should be updated.

Note that all programs are prefixed with sbl-*, to ease their
identification.

<h3> How can I report a bug and obtain feedback? </h3>

The SBL provides bug-support through a [Bugzilla interface][1]. See
the page [SBL Community][2] for more explanations.

<h3> How can I contact the authors? </h3>

For any questions about the SBL, just send an e-mail to
**sbl-contact@inria.fr**, as mentioned in the page [SBL Community][2]


[1]: http://sbl.inria.fr/bugzilla
[2]: http://sbl.inria.fr/sbl-community
[3]: http://sbl.inria.fr/license
[4]: http://sbl.inria.fr/doc/sbl-installation-guide.html
[5]: http://sbl.inria.fr/doc/group__sbl-applications.html
[6]: http://sbl.inria.fr/doc/sbl-devel-with-sbl-tutorial.html
[7]: http://sbl.inria.fr/doc/group__sbl-core.html
[8]: http://sbl.inria.fr/doc/group__sbl-models.html