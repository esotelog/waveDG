/* ------------------------------------------------------------------------
 *
 * SPDX-License-Identifier: LGPL-2.1-or-later
 * Copyright (C) 2006 - 2024 by the deal.II authors
 *
 * This file is part of the deal.II library.
 *
 * Part of the source code is dual licensed under Apache-2.0 WITH
 * LLVM-exception OR LGPL-2.1-or-later. Detailed license information
 * governing the source code and code contributions can be found in
 * LICENSE.md and CONTRIBUTING.md at the top level directory of deal.II.
 *
 * ------------------------------------------------------------------------
 *
 * Author: Wolfgang Bangerth, Texas A&M University, 2006
 */

#ifndef WAVE_CG_H       
#define WAVE_CG_H


#include <fstream>
#include <iostream>
#include <iomanip>
#include <exception>
#include <string>
#include <cmath>

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/function.h>
#include <deal.II/base/symmetric_tensor.h>
#include <deal.II/base/exceptions.h>       // for Assert and ExcMessage
#include <deal.II/base/point.h>  

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/vector.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/precondition.h>
//#include <deal.II/lac/affine_constraints.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_dgq.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools.h>
#include <deal.II/numerics/matrix_creator.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/base/utilities.h>

#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/grid_tools_geometry.h>

#include <deal.II/hp/fe_collection.h>
#include <deal.II/hp/fe_values.h>
#include <deal.II/hp/refinement.h>
 
#include "functions.h"
//#include "Param_handler.h"


namespace dii = dealii;
namespace diiM=dii::MeshWorker;


template <int dim>
  class waveDG
  {
  public:
    waveDG(const Parameters & prm);
    void run();
  private:
    void setup_system();
    void assemble_system();
    void add_DGfluxes();
    void assemble_source_term(const double & time);
    void timestep_loop();
    void solve_u();
    void solve_v();
    void output_results() const;
    //void output_results() const;

    dii::Triangulation<dim> mesh; 
    dii::FESystem<dim> fe;
    dii::DoFHandler<dim>  dof_handler;
    //dii::AffineConstraints<double> constraints;
  
    const dii::QGauss<dim> qformula;
    const dii::QGauss<dim-1> face_qformula;
    const dii::QGauss<dim> qsource;
    dii::SparsityPattern      sparsity_pattern;
    dii::SparseMatrix<double> mass_matrix;
    dii::SparseMatrix<double> stiffness_matrix;
    dii::SparseMatrix<double> matrix_u;
    dii::SparseMatrix<double> matrix_v;
    dii::Vector<double> solution_u, solution_v;
    dii::Vector<double> old_solution_u, old_solution_v;
    dii::Vector<double> source_term;
    dii::Vector<double> system_rhs;
  
    Parameters param;
    Source<dim> source_function;
    int timestep_number;
    std::vector<typename dii::DoFHandler<dim>::active_cell_iterator> source_cells;
    std::ofstream out;
  };


#include "template_waveDG.tcc"

#endif