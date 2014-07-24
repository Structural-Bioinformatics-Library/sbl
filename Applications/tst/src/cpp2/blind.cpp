#include "Application_manager_blind.h"
//#include "tests.h"

// to get started, run: ./blind.exe -f specs/fake.txt

/*****************************************************************************//**

Table of contents
\htmlonly
<ul>
<li> <span style="padding-left:0px"> <a HREF="#sec_files"> Architecture</a> </li>
<li> <span style="padding-left:0px"> <a HREF="#sec_picts"> Pictures</a> </li>
<li> <span style="padding-left:0px"> <a HREF="#sec_intro"> Introduction</a> </li>
</ul>
\endhtmlonly



\mainpage Overview of the package:

This package implements several two-sample tests in high-dimensional space.



\section sec_files Architecture: Overview

<ul>
<li> RPTree.h: contains the T_RPTree class. This class only aims
at generically computing the spatial partition : all splitting rules
and statistical computations are deferred to functors passed in 
the traits class.
</li>

<li> Point_cloud.h: contains the data structures used to store
a point cloud, and a subset of it --- called a slice in this
project.  </li>

<li> Splitters.h: contains functors implementing splitting rules
used to build the T_RPTree.
</li>

<li> Two_sample_statistics.h: implements the statistical tests needed
on the nodes / leaves of the RPTree, as functors
</li>

<li> Instantiations.h : the file instantiating all the template
classes, and defining the types used in Application_manager_blind.
</li>

<li> Dim_d_tools.h : defines and implements some functors that compute some characteristics of point sets like diameter, mean, etc...
</li>

<li> VMD_engine.h : a class that generates a 3D VMD representation of a point cloud, the different slices obtained by 
the RPTree construction and the geometric objects separating them.
</li>

<li> xml_serialization.h : defines the different "serialize" functions required by the xml boost library to serialize RPTrees.

</li>

</ul>


\section sec_picts Pictures

\htmlonly
<a name="fig:xray"</a>
<center>
<table border>
<th Align=center>
<IMG ALIGN="MIDDLE" SRC="../../PICT/xray.jpg" HEIGHT="300"/>
<caption> X rays </caption>
</th>
</table>
</center>
\endhtmlonly



\section sec_intro Introduction

**********************************************************************************/


//#include "tests.h"



int main(int argc, char *argv[])
{
  //     test();  return EXIT_SUCCESS;

    Application_manager_blind app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
 
