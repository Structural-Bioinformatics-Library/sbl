#include <SBL/GT/SE3_representation.hpp>
#include <SBL/GT/SO3_representation.hpp>  
#include <CGAL/Gmpfr.h> 
#include <boost/regex.hpp>
#include <boost/program_options.hpp>
#include <iostream>
#include <fstream>
#include <eigen3/Eigen/Geometry>

// Number types for input and internal calculations
typedef CGAL::Gmpfr NT;
typedef SBL::GT::T_SE3_representation<double, NT> SE3_rep;


typedef Eigen::Vector<double,3> PointPosition;
//typedef T_SO3_representation<NT,double> SO3_rep;

std::vector<double> get_doubles_in_string(const std::string& s) {
    std::vector<double> doubles;
    boost::regex double_regex(R"([+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?)");
    boost::sregex_iterator it(s.begin(), s.end(), double_regex);
    boost::sregex_iterator end;
    for (; it != end; ++it) {
        doubles.push_back(std::stod(it->str()));
    }
    return doubles;
}

// Reading the different formats specified in the user manual
void read_input_file (std::string filename, SE3_rep& se3_initial, SE3_rep& se3_final, bool& work){
  std::ifstream file(filename);
  std::vector<SE3_rep> input_representations;
  std::vector<double> input_numbers;
  if (file.is_open()){
    std::string line;
    while (std::getline(file, line)){
      if (line[0]=='#') continue;
      SE3_rep se3_rep;
      if (line[0]=='t'){
        input_numbers = get_doubles_in_string(line);
        if (input_numbers.size() == 3){
          Eigen::Matrix<double,3,1> translation_vector = Eigen::Matrix<double,3,1>(input_numbers[0], input_numbers[1], input_numbers[2]);
          se3_rep = SE3_rep(translation_vector, (Eigen::Matrix<double,3,3>::Identity()));
        }
        else {
          std::cout << "Error in reading translation vector. It must have exactly 3 entries" << std::endl;
          work = false; return;
        }
      }
      else if (line[0]=='q'){
        input_numbers = get_doubles_in_string(line);
        if (input_numbers.size() == 7){
          Eigen::Matrix<double,3,1> translation_vector = Eigen::Matrix<double,3,1>(input_numbers[0], input_numbers[1], input_numbers[2]);
          Eigen::Quaternion<double> quaternion = Eigen::Quaternion<double>(input_numbers[3], input_numbers[4], input_numbers[5], input_numbers[6]);
          se3_rep = SE3_rep(translation_vector, quaternion.toRotationMatrix());
        } 
      
        else{
          std::cout << "Error in reading quaternion. It must have exactly 7 entries. First 3 for the translation and next 4 for the quaternion direction" << std::endl;
          work = false; return;
        }
      }
      else if (line[0]=='a'){
        input_numbers = get_doubles_in_string(line);
        if (input_numbers.size() == 7){
          Eigen::Matrix<double,3,1> translation_vector = Eigen::Matrix<double,3,1>(input_numbers[0], input_numbers[1], input_numbers[2]);
          Eigen::AngleAxis<double> angle_axis = Eigen::AngleAxis<double>(input_numbers[6], Eigen::Vector3<double>(input_numbers[3], input_numbers[4], input_numbers[5]));
          Eigen::Quaternion<double> quaternion = Eigen::Quaternion<double>(angle_axis);
          se3_rep = SE3_rep(translation_vector, quaternion.toRotationMatrix());
        } 
        else if (input_numbers.size()==6){
          Eigen::Matrix<double,3,1> translation_vector = Eigen::Matrix<double,3,1>(input_numbers[0], input_numbers[1], input_numbers[2]);
          double unit_vector_theta = input_numbers[3];
          double unit_vector_phi = input_numbers[4];
          double x = cos(unit_vector_theta)*sin(unit_vector_phi), y = sin(unit_vector_theta)*sin(unit_vector_phi), z = cos(unit_vector_phi);
          Eigen::AngleAxis<double> angle_axis = Eigen::AngleAxis<double>(input_numbers[5], Eigen::Vector3<double>(x, y, z));
          Eigen::Quaternion<double> quaternion = Eigen::Quaternion<double>(angle_axis);
          se3_rep = SE3_rep(translation_vector, quaternion.toRotationMatrix());
        }
        else{
          std::cout << "Error in reading angle axis. It must have exactly 7 entries for cartesian-axes representation. First 3 for the translation, next 3 for the axis direction and last for the angle \n OR \n It must have exactly 6 entries for cartesian-axes representation. First 3 for the translation, next 2 for the axis direction and last for the angle" << std::endl;
          work = false; return;

        }
      }
      else if (line[0]=='f'){
        input_numbers = get_doubles_in_string(line);
        if (input_numbers.size() == 18){
          Eigen::Matrix<double,3,1> origin1 = Eigen::Matrix<double,3,1>(input_numbers[0], input_numbers[1], input_numbers[2]);
          Eigen::Matrix<double,3,1> vector1 = Eigen::Matrix<double,3,1>(input_numbers[3], input_numbers[4], input_numbers[5]);
          Eigen::Matrix<double,3,1> vector2 = Eigen::Matrix<double,3,1>(input_numbers[6], input_numbers[7], input_numbers[8]);
          Eigen::Matrix<double,3,1> origin2 = Eigen::Matrix<double,3,1>(input_numbers[9], input_numbers[10], input_numbers[11]);
          Eigen::Matrix<double,3,1> vector3 = Eigen::Matrix<double,3,1>(input_numbers[12], input_numbers[13], input_numbers[14]);
          Eigen::Matrix<double,3,1> vector4 = Eigen::Matrix<double,3,1>(input_numbers[15], input_numbers[16], input_numbers[17]);
          vector1.normalize(); vector2.normalize(); vector3.normalize(); vector4.normalize();
          Eigen::Matrix<double,3,1> cross1 = vector1.cross(vector2);
          Eigen::Matrix<double,3,1> cross2 = vector3.cross(vector4);
          cross1.normalize(); cross2.normalize();
          Eigen::Matrix<double,3,3> matrix1, matrix2;
          matrix1.col(0) = vector1; matrix1.col(1) = vector2; matrix1.col(2) = cross1;
          matrix2.col(0) = vector3; matrix2.col(1) = vector4; matrix2.col(2) = cross2;
          Eigen::Matrix<double,3,3> rotation_matrix = matrix1.inverse()*matrix2;
          Eigen::Matrix<double,3,1> translation_vector = origin2 - origin1; 
          se3_rep = SE3_rep(translation_vector, rotation_matrix);
        }
        else if (input_numbers.size() == 14){
          Eigen::Matrix<double,3,1> origin1 = Eigen::Matrix<double,3,1>(input_numbers[0], input_numbers[1], input_numbers[2]);
          double theta_1 = input_numbers[3], phi_1 = input_numbers[4], theta_2 = input_numbers[5], phi_2 = input_numbers[6];
          Eigen::Matrix<double,3,1> origin2 = Eigen::Matrix<double,3,1>(input_numbers[7], input_numbers[8], input_numbers[9]);
          double _theta_1 = input_numbers[10], _phi_1 = input_numbers[11], _theta_2 = input_numbers[12], _phi_2 = input_numbers[13];
          double x1 = cos(theta_1)*sin(phi_1), y1 = sin(theta_1)*sin(phi_1), z1 = cos(phi_1);
          double x2 = cos(theta_2)*sin(phi_2), y2 = sin(theta_2)*sin(phi_2), z2 = cos(phi_2);
          double _x1 = cos(_theta_1)*sin(_phi_1), _y1 = sin(_theta_1)*sin(_phi_1), _z1 = cos(_phi_1);
          double _x2 = cos(_theta_2)*sin(_phi_2), _y2 = sin(_theta_2)*sin(_phi_2), _z2 = cos(_phi_2);
          Eigen::Matrix<double,3,1> vector1 = Eigen::Matrix<double,3,1>(x1, y1, z1), vector2 = Eigen::Matrix<double,3,1>(x2, y2, z2);
          Eigen::Matrix<double,3,1> _vector1 = Eigen::Matrix<double,3,1>(_x1,_y1,_z1), _vector2 = Eigen::Matrix<double,3,1>(_x2,_y2,_z2);
          Eigen::Matrix<double,3,1> cross_vector = vector1.cross(vector2), _cross_vector = _vector1.cross(_vector2);
          Eigen::Matrix<double,3,3> matrix1, matrix2;
          matrix1.col(0) = vector1; matrix1.col(1) = vector2; matrix1.col(2) = cross_vector;
          matrix2.col(0) = _vector1; matrix2.col(1) = _vector2; matrix2.col(2) = _cross_vector;
          Eigen::Matrix<double,3,3> rotation_matrix = matrix1.inverse()*matrix2;
          Eigen::Matrix<double,3,1> translation_vector = origin2 - origin1; 
          se3_rep = SE3_rep(translation_vector, rotation_matrix);
        }
        else{
          std::cout << "Error in reading from two vectors. It must have exactly 18 entries for cartesian-axes representation. First 3 for the center of the first frame, next 3 for the first vector of the first frame, next 3 for the second vector of the first frame, next 3 for the center of the second frame,next 3 for the first vector of the second frame and the last 3 for the second vector of the second frame \n OR \n It must have exactly 14 entries for cartesian-axes representation. First 3 for the center of the first frame, next 2 for the first vector of the first frame, next 2 for the second vector of the first frame, next 3 for the center of the second frame, next 2 for the first vector of the second frame and the last 2 for the second vector of the second frame. In this case the directions should be specified in terms of theta, phi pairs in radians." << std::endl;
          work = false; return;
          }
      }
      else{
        std::cout << "Error in reading the input file. The first character of each line must be t, q, a or f" << std::endl;
                  work = false; return;

      }
      input_representations.push_back(se3_rep);
      
    }
    se3_initial = input_representations[0];
    se3_final = input_representations[input_representations.size()-1]; 
    work = true; 
  file.close();
  }
  else {
    std::cout << "Unable to open file for parsing" << std::endl;
  }
}


void parse_command_line(int argc, char** argv, std::string& filename, unsigned& n, bool& work){
  boost::program_options::options_description desc("Allowed options");
  desc.add_options()
    ("help", "produce help message")
    ("input", boost::program_options::value<std::string>(), "input file")
    ("n", boost::program_options::value<unsigned>(), "number of steps in interpolation")
    ;
  boost::program_options::variables_map vm;
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, desc), vm);
  boost::program_options::notify(vm);
  if (vm.count("help")) {
    std::cout << desc << "\n";
    work = false; return;
  }
  if (vm.count("input")) {
    filename = vm["input"].as<std::string>();
    std::cout << "Input file was set to " << vm["input"].as<std::string>() << ".\n";
    work = true;
  }
  else {
    std::cout << "Input file was not set.\n";
    std::cout << desc << "\n";
    work = false; return; 
  }
  if (vm.count("n")) {
    n = vm["n"].as<unsigned>();
    std::cout << "Number of interpolations was set to " << vm["n"].as<unsigned>() << ".\n"; 
    work = true; return;
  }
  else{
    n = 10;
    std::cout << "Number of interpolations was not set.\n";
    std::cout << "Default value of 10 will be used.\n";
    work = true; return;
  }

  
}

// edges are pairs of points
void write_ply(const std::string &filename, const std::vector<PointPosition> &points, const std::vector<std::pair<int, int>> &edges) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Failed to open file " << filename << std::endl;
        return;
    }
    file << "ply\n";
    file << "format ascii 1.0\n";
    file << "element vertex " << points.size() << "\n";
    file << "property float x\n";
    file << "property float y\n";
    file << "property float z\n";
    file << "property uchar red\nproperty uchar blue\nproperty uchar green\n";
    file << "element edge " << edges.size() << "\n";
    file << "property int vertex1\n";
    file << "property int vertex2\n";
    file << "end_header\n";
    for (int i = 0; i < points.size(); ++i) {
        const auto point = points[i];
        float normalized_i = static_cast<float>(i) / static_cast<float>(points.size());
        uint8_t r = static_cast<uint8_t>(255 * normalized_i);
        uint8_t g = 0;
        uint8_t b = static_cast<uint8_t>(255 * (1 - normalized_i));
        file << point(0) << " " << point(1) << " " << point(2) << " " << static_cast<int>(r) <<" "<< static_cast<int>(g)<<" "<< static_cast<int>(b)<<"\n";
    }
    for (const auto &edge : edges) {
        file << edge.first << " " << edge.second << "\n";
    }
    file.close();
}

// Moving a frame represented by a tuple of four points
void generate_ply_from_tuples(const std::vector<std::tuple<PointPosition, PointPosition, PointPosition, PointPosition>> &tuples, const std::string &filename) {
    std::vector<PointPosition> points;
    std::vector<std::pair<int, int>> edges;
    int point_index = 0;
    
    for (const auto &tuple : tuples) {
        PointPosition center, end1, end2, end3;
        std::tie(center, end1, end2, end3) = tuple;
        
        int center_index = point_index;
        points.push_back(center);
        point_index++;
        
        int end_indices[3];
        for (int i = 0; i < 3; ++i) {
            end_indices[i] = point_index;
            points.push_back((i == 0) ? end1 : (i == 1) ? end2 : end3);
            point_index++;
        }
        
        for (int i = 0; i < 3; ++i) {
            edges.push_back(std::make_pair(center_index, end_indices[i]));
        }
    }
    
    write_ply(filename, points, edges);
    std::cout << "Generated PLY file " << filename << std::endl;
}





int main(int argc, char** argv){
  unsigned n = 10; SE3_rep se3_initial, se3_final; bool work = true; std::string filename;
  parse_command_line(argc, argv, filename, n, work);
  if (work){
    bool valid_rep = true;
    read_input_file(filename, se3_initial, se3_final, valid_rep);
    if (!valid_rep){ std::cout<<"Invalid representation in the input file"<<std::endl; return 0;}
    std::vector<SE3_rep> interpolation_path(n+1);
    se3_initial.interpolate(se3_final, n, std::back_inserter(interpolation_path));
    std::vector<std::tuple<PointPosition, PointPosition, PointPosition, PointPosition>> tuples;
    for (const auto &se3_rep : interpolation_path) {
        Eigen::Matrix<double,4,4> matrix = se3_rep.matrix();
        PointPosition center = matrix.block<3,1>(0,3) + matrix.block<3,3>(0,0) * PointPosition(0, 0, 0);
        PointPosition end1 = matrix.block<3,1>(0,3) + matrix.block<3,3>(0,0) * PointPosition(0.1, 0, 0);
        PointPosition end2 = matrix.block<3,1>(0,3) + matrix.block<3,3>(0,0) * PointPosition(0, 0.1, 0);
        PointPosition end3 = matrix.block<3,1>(0,3) + matrix.block<3,3>(0,0) * PointPosition(0, 0, 0.1);
        tuples.push_back(std::make_tuple(center, end1, end2, end3));
    }
    std::string output_filename = filename.substr(0, filename.find_last_of('.')) + ".ply";
    generate_ply_from_tuples(tuples, output_filename);
  }
}

