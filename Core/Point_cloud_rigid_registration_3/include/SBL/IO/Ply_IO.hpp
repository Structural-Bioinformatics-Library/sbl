#pragma once

#include <boost/format.hpp>

#include <fstream>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>


// Simple utilities to dump 3D point clouds in ply format
template <class PointContainer>
class T_Ply_IO{
  public:
  static void ply_header(std::ofstream& out, unsigned n, bool with_color);
  static void ply_add_pc(std::ofstream& out, const PointContainer& PC, unsigned r, unsigned g, unsigned b);
};

template <class PointContainer>
void T_Ply_IO<PointContainer>::ply_header(std::ofstream& out, unsigned n, bool with_color){
  out << "ply\n";
  out << "format ascii 1.0\n";
  out << "comment Cloud2 registered onto cloud1\n";
  out << boost::format("element vertex %d\n") % n;
  out << "property float x\nproperty float y\nproperty float z\n";

  if (with_color)
    out << "property uchar red\nproperty uchar green\nproperty uchar blue\n";
      
  out << "end_header\n";
}

template <class PointContainer>
void T_Ply_IO<PointContainer>::
ply_add_pc(std::ofstream& out, const PointContainer& PC, unsigned r, unsigned g, unsigned b){
  for(auto p : PC)
    out << boost::format("%.3f %.3f %.3f %d %d %d\n") % p.x() % p.y() % p.z() % r % g % b;
}

/*
// todo reuse  Ply_IO or amend this file with this function
void generate_ply_points_all(const std::vector<std::tuple<Point, std::tuple<int,int,int>>>& points, const std::string& filename) {
    std::ofstream ofs(filename);
    if (!ofs.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    ofs << "ply\n";
    ofs << "format ascii 1.0\n";
    ofs << "element vertex " << points.size() << "\n";
    ofs << "property float x\n";
    ofs << "property float y\n";
    ofs << "property float z\n";
    ofs << "property uchar red\n";
    ofs << "property uchar green\n";
    ofs << "property uchar blue\n";
    ofs << "end_header\n";
    for (const auto& point : points) {
        Point p;
        std::tuple<int,int,int> col;
        std::tie(p, col) = point;
        ofs << p.x() << " " << p.y() << " " << p.z() << " " << std::get<0>(col) << " " << std::get<1>(col) << " " << std::get<2>(col) << "\n";
    }
    ofs.close();
    std::cout << "PLY file created: " << filename << std::endl;
}
*/

template<class Point>
void generate_ply_points_all(const std::vector<std::tuple<Point, std::tuple<int,int,int>>>& points, const std::string& filename) {
    std::ofstream ofs(filename);
    if (!ofs.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }
    ofs << "ply\n";
    ofs << "format ascii 1.0\n";
    ofs << "element vertex " << points.size() << "\n";
    ofs << "property float x\n";
    ofs << "property float y\n";
    ofs << "property float z\n";
    ofs << "property uchar red\n";
    ofs << "property uchar green\n";
    ofs << "property uchar blue\n";
    ofs << "end_header\n";
    for (const auto& point : points) {
        Point p;
        std::tuple<int,int,int> col;
        std::tie(p, col) = point;
        ofs << p.x() << " " << p.y() << " " << p.z() << " " << std::get<0>(col) << " " << std::get<1>(col) << " " << std::get<2>(col) << "\n";
    }
    ofs.close();
    std::cout << "PLY file created: " << filename << std::endl;
}