

sbl-tripeptide-loop-closure.exe -f 1vfb.pdb --load-chains A --resids 11-13-15 --odir solutions  -s

(NT) Bond_lengths: 1.52 1.33 1.45 1.52 1.33 1.45 
(NT) Bond_angles: 1.94779 2.05076 2.0944 1.94779 2.05076 2.0944 1.94779 
(NT) Torsion_angles: 3.14159 3.14159 
(D) Bond_lengths: 1.52 1.33 1.45 1.52 1.33 1.45 
(D) Bond_angles: 1.94779 2.05076 2.0944 1.94779 2.05076 2.0944 1.94779 
(D) Torsion_angles: 3.14159 3.14159 
(NT) Bond_lengths: 1.52 1.33 1.45 1.52 1.33 1.45 
(NT) Bond_angles: 1.94779 2.05076 2.0944 1.94779 2.05076 2.0944 1.94779 
(NT) Torsion_angles: 3.14159 3.14159 
(NT) Bond_lengths: 1.52 1.33 1.45 1.52 1.33 1.45 
(NT) Bond_angles: 1.94779 2.05076 2.0944 1.94779 2.05076 2.0944 1.94779 
(NT) Torsion_angles: 3.14159 3.14159 

#10 0x00000000004a12af in SBL::CSB::T_Tripeptide_constraints_to_polynomial<CGAL::Algebraic_kernel_d_1<CGAL::Gmpq, CGAL::Gmpq, CGAL::internal::Algebraic_real_rep<CGAL::Gmpq, CGAL::Gmpq>, CGAL::internal::Descartes<CGAL::Polynomial<CGAL::Gmpq>, CGAL::Gmpq> > >::operator() (
    this=0x7fffffff976f, tlc_constraints=..., p_Output=..., Cnsts=...)
    at /user/fcazals/home/projects/proj-soft/sbl/Core/Tripeptide_loop_closure/include/SBL/CSB/Tripeptide_loop_closure.hpp:473
473	            Rationnal_coefs.push_back(Coeff(poly_coeff[index]));

