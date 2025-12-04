#ifndef PARAM
#define PARAM

#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/enable_observer_pointer.h>
#include <fstream>
#include <iostream>

namespace dii = dealii;

struct Parameters
{
  public:
    Parameters();
    double vp;
    double vs;
    double rho;
    double yfrac;

    //source parameters
    int stf_type;
    double fo;
    double source_rad;
    double M11;
    double M12;
    double M22;

    double loc_x;
    double loc_y;
    double loc_z;// in 2D this is not used

    // time discretization

    double tfactor; // (tfactor>0; total time = source duration)
    double theta;

    //mesh paramenters
    int nsamples; /*number of samples per min wavelength*/
    double meshscaling;/*meshsize=meshscaling*min_wavelength*/
    int sourcesampling; /* diameter of source will be sampled 6 times*/
    int nlayers;

    //fem
    int dim;
    int p_degree;
    double penalty;
};


class ParameterReader: public  dii::Subscriptor
{
public:

  ParameterReader(const std::string & parameter_file_);
  Parameters get_parameters();


private:

  void declare_parameters();
  void read_parameters();
  void pass_parameters ();

  const std::string parameter_file;

  //default constructed objects. Note: default constructors should be defined for these class objects
  dii::ParameterHandler  prm;
  Parameters param;

};

#endif