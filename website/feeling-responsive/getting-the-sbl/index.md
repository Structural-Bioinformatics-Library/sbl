---
title: Getting the SBL
author: tdreyfus
layout: page
header:
  title: Structural Bioinformatics Library
  image_fullwidth:
---
Two options are offered to get the SBL: <a HREF="#git-rep">cloning the project (Git)</a> , or <a HREF="#download-tar"> downloading the archives of the releases</a>.

## Cloning the Git repository

<a id="git-rep"></a> 

In the sequel, acquaintance with Git is assumed. See e.g. the following resources to start using Git:

  * <a HREF="http://git-scm.com/documentation"> From the official website</a> 
  * <a HREF="http://www.gitguys.com/"> GitGuys</a>

Cloning the Git repository consists in creating on one&#8217;s machine a local repository of the SBL, synchronyzed with the remote repository on this server&#8211;which is in read-only mode. Then, one can update his/her local repository by pulling the changes from the remote repository. Because this latter repository is read-only, no one can push his/her changes, though.

This method allows one to work with the SBL without any installation, and is especially simple since a unique command triggers an update.

To clone the repository from this server, run the following command:

**> git clone git+ssh://sbl.inria.fr/git/sbl.git**

In order to compile the applications, one must set the environment variable SBL_DIR to the path  
of the local repository hosting the library.

To update your library, upon moving into your local sbl repository, and simply type the command:

**> git pull**

## Downloading tar archives

<a id="download-tar"></a> 

It is possible to download a tarball of a stable version of the library from [ Downloads][1]. One archive is produced for each minor and major revision:

  * a minor revision includes new packages that complement those already existing, 
  * a major revision includes a new group of applications concerning a new biological context. 

Note that patches triggered by users&#8217; requests are not included in those archives, which only correspond to stable versions of the library. To benefit from them, clone the Git repository as indicated above.

## License

<a id="license"></a> 

The SBL is under an open-source like [license][2] for research and academics. Please read carefully the [license][2] before any use of the library.

 [1]: http://sbl.inria.fr/downloads
 [2]: http://sbl.inria.fr/license