#ifndef FUNCTIONS_H       
#define FUNCTIONS_H

#include <fstream>
#include <iostream>
#include <iomanip>
#include <exception>
#include <string>
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>

#include <deal.II/base/utilities.h>
#include <deal.II/base/function.h>
#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/symmetric_tensor.h>
#include <deal.II/base/exceptions.h> 
#include <deal.II/base/exception_macros.h>        // for Assert and ExcMessage
#include <deal.II/base/point.h>  
#include <deal.II/base/numbers.h>
#include <deal.II/base/tensor.h>

#include <deal.II/lac/full_matrix.h>

#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_interface_values.h>
#include <deal.II/fe/fe_dgq.h>

#include <deal.II/grid/tria.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_refinement.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/meshworker/dof_info.h>
#include <deal.II/meshworker/integration_info.h>
#include <deal.II/meshworker/mesh_loop.h>
#include <deal.II/meshworker/local_integrator.h>
#include <deal.II/meshworker/assembler.h>
#include <deal.II/meshworker/simple.h>

#include "Param_handler.h"
namespace dii = dealii;
namespace diiM=dii::MeshWorker;


template <int dim>
  class Source: public dii::Function <dim>
  {
   private:
    Parameters param;
    const double fo;
    const double source_rad;
    const int stf_type;
    const double M11, M12, M22;
    const double loc_x, loc_y, loc_z;
    
    double source_time (const double & t) const;
    double source_space (const dii::Point<dim> & p) const;

  public:
   Source(const Parameters & param_);
    virtual double value(const dii::Point<dim> & p,
                         const unsigned int component = 0) const override;
    
    double source_duration() const;

    std::vector<typename dii::DoFHandler<dim>::active_cell_iterator>
    find_source_cells(const dii::DoFHandler<dim> &dof_handler) const;

    dii::SymmetricTensor<2, dim> get_MT() const;
    static dii::Point<dim> get_source_position(const Parameters & prm);
    dii::Point<dim> source_pos;
   
  };

template <int dim>
 class Mesh_operations
 {
    private:
    static double calc_meshsize(const Parameters & prm) ;
    std::vector<dii::Point<dim>> get_boundary_points() const;
     const Parameters param;
    const double vs,vp, meshscaling;
    const int wavesamples, sourcesampling, nlayers;
    const double fo, source_rad;
    const std::vector<dii::Point<dim>> boundary_points;

    public:
    Mesh_operations(const Parameters & param_);
    static double convert_coord(const Parameters & prm,
                   const int & coord, 
                   const double & coord_value);
    void mesh_ufine(dii::Triangulation<dim> & mesh) const;
    void mesh_create(dii::Triangulation<dim> & mesh) const ;
    void source_refine(dii::Triangulation<dim> & mesh) const ;  
    const double meshsize;
 };

 template <int dim>
  class DG_utilities
  {
    private:
    Mesh_operations<dim> mesh_op;
    const double fcoord;
    const double vp, vs, rho;
    const double R;
    std::vector <dii::Point<dim>> endpoints_DG() const;

    public:
    DG_utilities (const Parameters & param_ );

    void face_flux(const diiM::DoFInfo<dim> &dofi,
                   const diiM::DoFInfo<dim> &dofj,
                   const diiM::IntegrationInfo<dim> &info); 

    void face_flux_uniform(const diiM::DoFInfo<dim> &dofi,
                   const diiM::DoFInfo<dim> &dofj,
                   const diiM::IntegrationInfo<dim> &info);  

    // Operator() wrapper for MeshWorker
    void operator()(const diiM::DoFInfo<dim> &dofi,
                    const diiM::DoFInfo<dim> &dofj,
                    const diiM::IntegrationInfo<dim> &info);

    void DG_face_cells(const dii::DoFHandler<dim> &dof_handler,
                       std::vector<typename dii::DoFHandler<dim>::active_cell_iterator> &cells_lower,
                       std::vector<typename dii::DoFHandler<dim>::active_cell_iterator> &cells_upper,
                       std::vector<typename dii::DoFHandler<dim>::face_iterator> &faces,
                       double & ff_coord) const;

 

  };

 
template <int dim>
  class InitialValuesU : public dii::Function<dim>
  {
  public:
    InitialValuesU();
    virtual void vector_value(const dii::Point<dim> & /*p*/,
                              dii::Vector<double> & value) const override;
  };

template <int dim>
  class InitialValuesV : public dii::Function<dim>
  {
  public:
    InitialValuesV();
    virtual void vector_value(const dii::Point<dim> & /*p*/,
                              dii::Vector<double> & value) const override;
  };

template <int dim>
dii::SymmetricTensor<4, dim> get_stiffness_tensor(const double & vp,
                                                  const double & vs,
                                                  const double & rho);


template <int dim>
dii::SymmetricTensor<2, dim> get_strain(const dii::FEValues<dim> & fe_values,
                                   const unsigned int & shape_func,
                                   const unsigned int  & q_point);

template <int dim>
dii::SymmetricTensor<2, dim> get_strain_comp(const dii::FEValues<dim> & fe_values,
                                            const unsigned int & shape_index,
                                            const unsigned int  & q_point);




double calc_time_interval(const double & space,
                         const double & vel);

void rounding_digits(double & value, 
                     const int & digits, 
                     bool roundown_flag=true);

void echo_parameters(const Parameters &params);


#include "template_functions.tcc"

#endif