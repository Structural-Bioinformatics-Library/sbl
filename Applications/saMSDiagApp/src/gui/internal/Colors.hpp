#ifndef _COLORS_HPP_
#define _COLORS_HPP_

#include <time.h>

struct Color_type
{

  typedef std::vector<double> RGB_triple;

 public:

  static RGB_triple get_color(double r, double g, double b){
    RGB_triple color_vec; 
    color_vec.push_back(r);
    color_vec.push_back(g);
    color_vec.push_back(b);
    return color_vec;
  }

  static void reset_random_color(unsigned s = time(NULL))
  {
    std::srand(s);
  }

  static double get_random_number(unsigned n = 1000){
    return (double)(std::rand() % (n+1)) / (double)n;
  }

  static RGB_triple next_random_color(unsigned n = 1000){
    double r = get_random_number(n);
    double g = get_random_number(n);
    double b = get_random_number(n);
    return get_color(r, g, b);
  }

 static RGB_triple get_black(){
    RGB_triple color_vec;
    color_vec.push_back(0.);
    color_vec.push_back(0.);
    color_vec.push_back(0.);
    return color_vec;

  }
 static RGB_triple get_white(){
    RGB_triple color_vec;
    color_vec.push_back(1.);
    color_vec.push_back(1.);
    color_vec.push_back(1.);
    return color_vec;

  }
  static RGB_triple get_red(){
    RGB_triple color_vec;
    color_vec.push_back(1.);
    color_vec.push_back(0.);
    color_vec.push_back(0.);
    return color_vec;
  }
  static RGB_triple get_pink(){
    RGB_triple color_vec;
    color_vec.push_back(1.);
    color_vec.push_back(0.41);
    color_vec.push_back(0.70);
    return color_vec;
  }
  static RGB_triple get_purple(){
    RGB_triple color_vec;
    color_vec.push_back(0.62);
    color_vec.push_back(0.12);
    color_vec.push_back(1);
    return color_vec;
  }
  static RGB_triple get_blue(){
    RGB_triple color_vec;
    color_vec.push_back(0.);
    color_vec.push_back(0.);
    color_vec.push_back(1.);
    return color_vec;
  }
  static RGB_triple get_cyan(){
    RGB_triple color_vec;
    color_vec.push_back(0.);
    color_vec.push_back(1.);
    color_vec.push_back(1.);
    return color_vec;
  }
   static RGB_triple get_light_blue(){
    RGB_triple color_vec;
    color_vec.push_back(0.67);
    color_vec.push_back(0.84);
    color_vec.push_back(0.9);
    return color_vec;
  } 
   static RGB_triple get_dark_blue(){
    RGB_triple color_vec;
    color_vec.push_back(0.);
    color_vec.push_back(0.);
    color_vec.push_back(0.5);
    return color_vec;
  }
  static RGB_triple get_light_slate_blue__purple(){
    RGB_triple color_vec;
    color_vec.push_back(0.51);
    color_vec.push_back(0.43);
    color_vec.push_back(1.);
    return color_vec;
  }
  static RGB_triple get_spring_green(){
    RGB_triple color_vec;
    color_vec.push_back(0.);
    color_vec.push_back(1.);
    color_vec.push_back(0.5);
    return color_vec;
  }
  static RGB_triple get_dark_green(){
    RGB_triple color_vec;
    color_vec.push_back(0.);
    color_vec.push_back(0.4);
    color_vec.push_back(0.);
    return color_vec;
  }
  static RGB_triple get_green(){
    RGB_triple color_vec;
    color_vec.push_back(0.);
    color_vec.push_back(1.);
    color_vec.push_back(0.);
    return color_vec;
  }
  static RGB_triple get_lawn_green(){
    RGB_triple color_vec;
    color_vec.push_back(0.48);
    color_vec.push_back(0.98);
    color_vec.push_back(0.);
    return color_vec;
  }
  static RGB_triple get_yellow(){
    RGB_triple color_vec;
    color_vec.push_back(1.);
    color_vec.push_back(1.);
    color_vec.push_back(0.);
    return color_vec;
  }
  static RGB_triple get_orange(){
    RGB_triple color_vec;
    color_vec.push_back(1.);
    color_vec.push_back(0.5);
    color_vec.push_back(0.);
    return color_vec;
  }
  static RGB_triple get_orange_red(){
    RGB_triple color_vec;
    color_vec.push_back(1.);
    color_vec.push_back(0.35);
    color_vec.push_back(0.);
    return color_vec;
  }
  static RGB_triple get_brown(){
    RGB_triple color_vec;
    color_vec.push_back(0.64);
    color_vec.push_back(0.16);
    color_vec.push_back(0.16);
    return color_vec;
  }

};

#endif
