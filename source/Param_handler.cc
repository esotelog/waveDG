#include "Param_handler.h"

Parameters::Parameters():

    vp(2200.0),
    vs(1500.0),
    rho(1600.0),
    yfrac(0.6),

    //source parameters
    stf_type(1),
    fo(30.0),
    source_rad(2.5),
    M11(1.0),
    M12(0.0),
    M22(1.0),

    loc_x(0.5),
    loc_y(0.5),
    loc_z(0.5),// in 2D this is not used

    // time discretization

    tfactor(0.5), // (tfactor>0; total time = source duration)
    theta(0.5),

    //mesh paramenters
    nsamples(12), /*number of samples per min wavelength*/
    meshscaling(1.5), /*meshsize=meshscaling*min_wavelength*/
    sourcesampling(10),/* diameter of source will be sampled 6 times*/
    nlayers(3),

    //fem
    dim(2),
    p_degree(2),
    penalty(2)
    {}

    
/*ParameterReader class
 * ********************
 */

ParameterReader::ParameterReader(const std::string & parameter_file_):
  parameter_file(parameter_file_)
{
  void declare_parameters();
  void read_parameters();
  void pass_parameters ();
}

/*Declare Parameters
 * *****************
 */
void ParameterReader::declare_parameters()
{
   prm.enter_subsection("Medium");
   {
    prm.declare_entry("vp",
                      std::to_string(param.vp),
                      dii::Patterns::Double(0),
                      "compressional velocity");

    prm.declare_entry("vs",
                      std::to_string(param.vs),
                      dii::Patterns::Double(0),
                      "shear velocity");

    prm.declare_entry("rho",
                      std::to_string(param.rho),
                      dii::Patterns::Double(0),
                      "density");

    prm.declare_entry("yfrac",
                      std::to_string(param.yfrac),
                      dii::Patterns::Double(0),
                      "density");
  }
  prm.leave_subsection();

  prm.enter_subsection("Source");
   {

    prm.declare_entry("stf_type",
                      std::to_string(param.stf_type),
                      dii::Patterns::Integer(0),
                      "central frequency");

    prm.declare_entry("fo",
                      std::to_string(param.fo),
                      dii::Patterns::Double(0),
                      "central frequency");

    prm.declare_entry("source_rad",
                      std::to_string(param.source_rad),
                      dii::Patterns::Double(0),
                      "source_radius");
    
    prm.declare_entry("M11",
                      std::to_string(param.M11),
                      dii::Patterns::Double(0),
                      "source_radius");

    prm.declare_entry("M12",
                      std::to_string(param.M12),
                      dii::Patterns::Double(0),
                      "source_radius");

    prm.declare_entry("M22",
                      std::to_string(param.M22),
                      dii::Patterns::Double(0),
                      "source_radius");

    prm.declare_entry("loc_x",
                      std::to_string(param.loc_x),
                      dii::Patterns::Double(0),
                      "source x coordinate");

    prm.declare_entry("loc_y",
                      std::to_string(param.loc_y),
                      dii::Patterns::Double(0),
                      "source y coordinate");

    prm.declare_entry("loc_z",
                      std::to_string(param.loc_z),
                      dii::Patterns::Double(0),
                      "source z coordinate");          
  }
  prm.leave_subsection();

  prm.enter_subsection("Discretization");
   {
    prm.declare_entry("fo",
                      std::to_string(param.tfactor),
                      dii::Patterns::Double(0),
                      "total time factor");

    prm.declare_entry("nsamples",
                      std::to_string(param.nsamples),
                      dii::Patterns::Integer(0),
                      "samples per wavelength");

    prm.declare_entry("meshsclaing",
                      std::to_string(param.meshscaling),
                      dii::Patterns::Double(0),
                      "mesh size =meshscaling*wavelength");

    prm.declare_entry("sourcesampling",
                      std::to_string(param.sourcesampling),
                      dii::Patterns::Integer(0),
                      "samples per source radius");
    
    prm.declare_entry("nlayers",
                      std::to_string(param.sourcesampling),
                      dii::Patterns::Integer(0),
                      "samples per source radius");
            
  }
  prm.leave_subsection();

  prm.enter_subsection("FEM");
  {
    prm.declare_entry("dim",
                      std::to_string(param.dim),
                      dii::Patterns::Integer(0),
                      "dimensionality");

    prm.declare_entry("p_degree",
                      std::to_string(param.p_degree),
                      dii::Patterns::Integer(0),
                      "shape function polynomial degree");
    
   prm.declare_entry("penalty",
                      std::to_string(param.penalty),
                      dii::Patterns::Double(0),
                      "shape function polynomial degree");
  }

   prm.leave_subsection();
}

/*Read Parameters from file
 * ***********************
 */

void ParameterReader::read_parameters ()
{
  std::ifstream in(parameter_file);
  if(in.is_open())
    dii::ExcMessage("Cannot open parameter file");
  prm.parse_input (in, parameter_file);
}


/*Pass parameters to structure
 * ***********************
 */

void ParameterReader::pass_parameters()

{
  prm.enter_subsection("Medium");
     param.vp =prm.get_double("vp");
     param.vs =prm.get_double("vs");
     param.rho =prm.get_double("rho");
     param.yfrac =prm.get_double("yfrac");
  prm.leave_subsection();

  prm.enter_subsection("Source");
     param.stf_type =prm.get_integer("stf_type");
     param.fo =prm.get_double("fo");
     param.source_rad =prm.get_double("source_rad");
     param.M11 =prm.get_double("M11");
     param.M12 =prm.get_double("M12");
     param.M22 =prm.get_double("M22");
     param.rho =prm.get_double("rho");
     param.loc_x =prm.get_double("loc_x");
     param.loc_y =prm.get_double("loc_y");
     param.loc_z =prm.get_double("loc_z");
  prm.leave_subsection();

  prm.enter_subsection("Discretization");
     param.tfactor =prm.get_double("tfactor");
     param.nsamples =prm.get_integer("nsamples");
     param.meshscaling =prm.get_double("meshscaling");
     param.sourcesampling =prm.get_integer("sourcesampling");
     param.nlayers =prm.get_integer("nlayers");
  prm.leave_subsection();

  prm.enter_subsection("FEM");
     param.dim =prm.get_integer("dim");
     param.p_degree =prm.get_integer("p_degree");
     param.penalty =prm.get_integer("penalty");
  prm.leave_subsection();

}

Parameters ParameterReader::get_parameters()
{
  return param;
}
