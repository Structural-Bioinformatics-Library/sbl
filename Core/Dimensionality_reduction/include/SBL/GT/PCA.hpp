#ifndef __SBL_PCA__
#define __SBL_PCA__

#include <Eigen/Dense>
#include <tuple>
#include <vector>

/**
 *  \sbl_add_package_main_class{Dimensionality_reduction, T_PCA,
   PCA class creating a SE(3) transform between trivial axis and given points, }
 * \brief Principal Component Analysis (PCA) on a 3D point cloud.
 *
 * Computes the centroid and the three principal axes of a point set by
 * eigendecomposition of the \f$3\times3\f$ covariance matrix. The axes
 * matrix is corrected to have determinant \f$+1\f$ (right-handed frame).
 *
 * The static method \c find_transformation recovers the SE(3) rigid motion
 * that best maps one point cloud onto another by aligning their PCA frames.
 *
 * \tparam FT  Floating-point number type (default \c double).
 */
template <class FT = double>
class T_PCA{
public:       
    using Point_3 = typename Eigen::Vector<FT, 3>;
    using Matrix_3 = Eigen::Matrix<FT, 3, 3> ;
    using Vector_3 = Eigen::Vector<FT, 3>;

    std::vector<Point_3> m_point_cloud; ///< Input point cloud.
    Matrix_3 m_axes;                    ///< Eigenvectors as columns (ascending eigenvalue order).
    Point_3 m_center;                   ///< Centroid of the point cloud.

    /// Return the centroid.
    Point_3 center() const { return m_center; }

    /// Construct and immediately run PCA on \p point_cloud.
    T_PCA(const std::vector<Point_3>& point_cloud) : m_point_cloud(point_cloud), m_center(0,0,0){
        for (const auto& point : point_cloud)
            m_center += point;
        m_center /= point_cloud.size();
        perform_pca();
    }

    /// Run PCA: compute covariance matrix and extract eigenvectors/values.
    void perform_pca() {
        unsigned n = m_point_cloud.size();
        Eigen::Matrix<FT, Eigen::Dynamic, 3> data_matrix(n, 3);
        // Subtract the centroid and populate the data matrix
        for (unsigned i=0; i<n; i++)  
            for(unsigned j=0; j<3; j++)
                data_matrix(i, j) = m_point_cloud[i][j] - m_center[j];
        
        // Compute the covariance matrix
        Matrix_3 covariance_matrix = data_matrix.transpose() * data_matrix / FT(n - 1);

        // Compute eigenvalues and eigenvectors
        Eigen::SelfAdjointEigenSolver<Matrix_3> eigen_solver(covariance_matrix);
        m_axes = eigen_solver.eigenvectors();
        FT sign = m_axes.determinant();  //PCA can give det=1 or det=-1 axes. Make it equal to 1

        if(sign < 0)
            for(unsigned i=0; i<3; i++)
                m_axes(i, 2) *= -1; //Swap the 3rd eigen vector

    }

    /// Return all three principal axes as columns of a \f$3\times3\f$ matrix.
    Matrix_3 axes() const{ return m_axes;}
    /// Return the \p i-th principal axis (0 = smallest eigenvalue).
    Vector_3 axis(unsigned i) const { return m_axes.col(i);}
    Matrix_3 get_axes_matrix() const {return m_axes;}
    Vector_3 get_center_vector() const {return m_center;}
    /// Return the principal direction (largest eigenvalue).
    Vector_3 get_main_direction() const {return m_axes.col(2);}

    /**
     * \brief Find the SE(3) rigid motion mapping \p start_positions onto \p end_positions.
     *
     * Aligns the PCA frames of the two point clouds, resolving the sign
     * ambiguity of PCA axes (8 cases) by minimizing the total squared distance
     * between transformed start points and their nearest end points.
     *
     * \tparam SE3Group  A rigid motion type with a frame-pair constructor
     *                   \c SE3Group(centerA, axesA, centerB, axesB).
     * \param start_positions  Source point cloud.
     * \param end_positions    Target point cloud.
     * \return  The best-fit rigid motion.
     */
    template<class SE3Group> static SE3Group find_transformation(const std::vector<Vector_3>& start_positions, const std::vector<Vector_3>& end_positions);
};

template <class FT>
template <class SE3Group> 
SE3Group T_PCA<FT>::find_transformation(const std::vector<Vector_3>& start_positions, const std::vector<Vector_3>& end_positions) {
    //Find the group element matching the transformation start -> end i.e. for all (x,y,z) in start, G(x,y,z) is in end
    //1) first make PCA for start ; end
    T_PCA pca1(start_positions), pca2(end_positions);

    //2) as PCA gives the 3 axes but up to a sign, flip each vector in end_PCA to find the good configurations (8 cases to check)
    double best_total_distance = INFINITY;
    Matrix_3 best_axes2;
    for(double e1=-1; e1<=1; e1+=2) for(double e2=-1; e2<=1; e2+=2){
        double e3 = e1*e2; //So that determinant of axes stay the same
        Matrix_3 M{{e1, 0, 0}, {0, e2, 0}, {0, 0, e3}};
        SE3Group se3(pca1.get_center_vector(), pca1.get_axes_matrix(), pca2.get_center_vector(), pca2.get_axes_matrix()*M);
        //Test relevance of se3rep : if should map all initial points to final points
        double total_distance = 0;
        for(const Vector_3& P : start_positions){
            Vector_3 image_P = se3.transform_point(P);
            //find nearest point to G(P)
            double cur_dist = INFINITY;
            for (const Vector_3& Pf : end_positions){  
                double tmp = pow(Pf[0]-image_P[0], 2) + pow(Pf[1]-image_P[1], 2) + pow(Pf[2]-image_P[2], 2);
                if(cur_dist > tmp)
                    cur_dist = tmp;
            }
            total_distance += cur_dist;
        }

        if(total_distance < best_total_distance){
            best_total_distance = total_distance;
            best_axes2 = pca2.get_axes_matrix()*M;
        }   
    }

    return SE3Group(pca1.get_center_vector(), pca1.get_axes_matrix(), pca2.get_center_vector(), best_axes2);
}



#endif //__SBL_PCA__