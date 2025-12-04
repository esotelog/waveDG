
//constructor 
template<int dim>
   waveDG<dim>::waveDG(const Parameters &prm):
    fe(dii::FE_DGQ<dim>(prm.p_degree) ^ dim),
    dof_handler(mesh),
    qformula(fe.degree + 1),
    face_qformula(fe.degree + 1),
    qsource (fe.degree +2),
    param(prm),
    source_function(param),
    timestep_number(1)
    
   { 
    out.open ("waveDG_log.txt");
    std::cout<< "constructor called" <<std::endl;
   }

template<int dim>
  void waveDG<dim>::setup_system()
  {    
    Mesh_operations<dim> mesh_op(param);
    //uniform fine mesh
    //mesh_ufine( mesh);

    //creating a uniform mesh  
    mesh_op.mesh_create(mesh);

    //refinement around source
    mesh_op.source_refine (mesh);


    std::cout << "Number of active cells: " << mesh.n_active_cells()
                << std::endl;

    dof_handler.distribute_dofs(fe);
  
    std::cout << "Number of degrees of freedom: " << dof_handler.n_dofs()
                << std::endl
                << std::endl;
    // hafdling hanging nodes (due to local refinement)
    //constraints.clear();
    //dii::DoFTools::make_hanging_node_constraints(dof_handler, constraints);   
    //constraints.close();  
  
    dii::DynamicSparsityPattern dsp(dof_handler.n_dofs(), dof_handler.n_dofs());
    dii::DoFTools::make_flux_sparsity_pattern(dof_handler, dsp);
    sparsity_pattern.copy_from(dsp);
 
    //initializing global matrices
    mass_matrix.reinit(sparsity_pattern);
    stiffness_matrix.reinit(sparsity_pattern);
    matrix_u.reinit(sparsity_pattern);
    matrix_v.reinit(sparsity_pattern);
    
    // initializing  global vectors
    solution_u.reinit(dof_handler.n_dofs());
    solution_v.reinit(dof_handler.n_dofs());
    old_solution_u.reinit(dof_handler.n_dofs());
    old_solution_v.reinit(dof_handler.n_dofs());
    source_term.reinit(dof_handler.n_dofs());
    system_rhs.reinit(dof_handler.n_dofs());

    //finding cells containing the source ()

    source_cells = source_function.find_source_cells(dof_handler);
   // writing to file
    out << "Number of active cells: " << mesh.n_active_cells()
                << std::endl;
    
    out << "Number of degrees of freedom: " << dof_handler.n_dofs()
                << std::endl
                << std::endl;

  }

template<int dim>
  void waveDG<dim>::assemble_system()
  {
    std::cout << " assembly begins " << std::endl;
    out << " assembly begins " << std::endl;
    //creating mass matrix
    /********************** */
    dii::MatrixCreator::create_mass_matrix(dof_handler,
                                           qformula,
                                           mass_matrix);
    //constraints.condense(mass_matrix); //hadling hanging nodes. 
    // Hanging nodes will be addressed in the time loop


    //Assembly of stiffness matrix
    /**************************** */
    
    const dii::SymmetricTensor<4, dim> stiffness_tensor = 
                                       get_stiffness_tensor<dim>(param.vp,param.vs,param.rho);
    dii::FEValues<dim> fe_values(fe,
                                 qformula,
                                 dii::update_values | dii::update_gradients |
                                 dii::update_quadrature_points | dii::update_JxW_values);

    const unsigned int dofs_per_cell = fe.n_dofs_per_cell();
    const unsigned int n_q_points    = qformula.size();
    dii::FullMatrix<double> cell_stiffness_matrix(dofs_per_cell, dofs_per_cell);
    //dii::Vector<double>     cell_rhs(dofs_per_cell);

    std::vector<dii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    //assembly per cell
    for (const auto &cell : dof_handler.active_cell_iterators())
    
        {
          cell_stiffness_matrix = 0;
          //cell_rhs    = 0;
          fe_values.reinit(cell);
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
              for (unsigned int q_point = 0; q_point < n_q_points; ++q_point)
                {
                  const dii::SymmetricTensor<2, dim>
                    eps_phi_i = get_strain(fe_values, i, q_point),
                    eps_phi_j = get_strain(fe_values, j, q_point);

                    cell_stiffness_matrix(i, j) += (eps_phi_i *  stiffness_tensor *  eps_phi_j) *                    
                                          fe_values.JxW(q_point); 
                }
          //Trasfer local cell matrix to global laplace_matrix
          cell->get_dof_indices(local_dof_indices);

            for (unsigned int i=0; i<dofs_per_cell; ++i)               
                  for (unsigned int j=0; j<dofs_per_cell; ++j)        
                     stiffness_matrix.add(local_dof_indices[i],
                                         local_dof_indices[j],
                                         cell_stiffness_matrix(i,j));
                      
          //constraints.distribute_local_to_global(cell_matrix, local_dof_indices, laplace_matrix); //including hanging nodes
          }//enf of loop by cell dof   

    //constraints.condense(laplace_matrix); 

    std::cout << " assembly completed " <<std::endl <<std::endl;
    out << " assembly completed" << std::endl;
  }


template<int dim>
  void waveDG<dim>::add_DGfluxes()
  {     
    DG_utilities<dim> DG_op(param); 
    
    // MeshWorker integration info box
    diiM::IntegrationInfoBox<dim> info_box;
    
    // Update flags for face integration
    dii::UpdateFlags face_flags = dii::update_values | 
                                  dii::update_gradients |
                                  dii::update_quadrature_points |
                                  dii::update_JxW_values |
                                  dii::update_normal_vectors;
    
    info_box.add_update_flags_face(face_flags);
    info_box.initialize(fe, dii::StaticMappingQ1<dim>::mapping);
    info_box.initialize_update_flags();
    info_box.initialize(fe, dii::StaticMappingQ1<dim>::mapping, 
                        dii::QGauss<dim>(0), face_qformula, dii::QGauss<dim-1>(0));

    // DoFInfo
    diiM::DoFInfo<dim> dof_info(dof_handler);

    // Assembler
    diiM::Assembler::MatrixSimple<dii::SparseMatrix<double>> assembler;
    assembler.initialize(stiffness_matrix);

    // MeshWorker loop over interior faces
    diiM::loop<dim, dim>(
      dof_handler.begin_active(),
      dof_handler.end(),
      dof_info,
      info_box,
      nullptr,     // cell worker (skip)
      nullptr,     // boundary worker (skip)
      DG_op,       // interior face worker
      assembler
    );
  }

  template<int dim>
  void waveDG<dim>::assemble_source_term( const double & time)
  {
    source_function.set_time(time);
    //get the moment tensor
    dii::SymmetricTensor<2,dim> M = source_function.get_MT();


    dii::FEValues<dim> fe_values(fe,
                                 qformula,
                                 dii::update_values | dii::update_gradients |
                                 dii::update_quadrature_points | dii::update_JxW_values);

    const unsigned int dofs_per_cell = fe.n_dofs_per_cell();
    const unsigned int n_q_points    = qformula.size();
    dii::Vector<double>   cell_rhs(dofs_per_cell);

    std::vector<dii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    for (const auto &cell : source_cells )
     {
          cell_rhs    = 0;
          fe_values.reinit(cell);

          for (unsigned int q_point = 0; q_point < n_q_points; ++q_point)
          { 
            dii::Point<dim> p=fe_values.quadrature_point(q_point);
            double source_value= source_function.value(p);

            for (unsigned int i = 0; i < dofs_per_cell; ++i)
              {
              // component of dof
              const unsigned int comp_i =
                                   fe.system_to_component_index(i).first;
              // 2) ∂shape_i / ∂x_j for j=0..dim-1
              dii::Tensor<1,dim> grad_phi_i = fe_values.shape_grad(i, q_point);
              double force_i =0.0;

              for (unsigned int j = 0; j < dim; ++j)
               { 
                force_i += M[comp_i][j] * grad_phi_i[j];               
               }


              cell_rhs(i) +=  source_value*force_i*fe_values.JxW(q_point); 
              }
          }
          cell->get_dof_indices(local_dof_indices);
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
              source_term(local_dof_indices[i]) += cell_rhs(i);
     }
  }

  template <int dim>
   void waveDG<dim>::solve_u()
   {
    dii::SolverControl   solver_control(1000, 1e-8 * system_rhs.l2_norm());
    dii::SolverCG<dii::Vector<double>> cg(solver_control);
    dii::PreconditionSSOR<dii::SparseMatrix<double>> preconditioner_ssor;
    // Choose an over-relaxation factor (omega), often between 1.0 and 1.5.
    const double omega = 1.2;
    preconditioner_ssor.initialize(matrix_u, omega);
    cg.solve(matrix_u, solution_u, system_rhs, preconditioner_ssor);
  

    std::cout << "   u-equation: " << solver_control.last_step()
              << " CG iterations." << std::endl;
     out << "   u-equation: " << solver_control.last_step()
              << " CG iterations." << std::endl;
   }

  template <int dim>
   void waveDG<dim>::solve_v()
   {
    dii::SolverControl            solver_control(1000, 1e-8 * system_rhs.l2_norm());
    dii::SolverCG<dii::Vector<double>> cg(solver_control);
    dii::PreconditionSSOR<dii::SparseMatrix<double>> preconditioner_ssor;
    // Choose an over-relaxation factor (omega), often between 1.0 and 1.5.
    const double omega = 1.2;
    preconditioner_ssor.initialize(matrix_v, omega);
    cg.solve(matrix_v, solution_v, system_rhs, preconditioner_ssor);
   

    std::cout << "   v-equation: " << solver_control.last_step()
              << " CG iterations." << std::endl;
    
              out << "   v-equation: " << solver_control.last_step()
              << " CG iterations." << std::endl;
   }

  template <int dim>
    void waveDG<dim>::output_results () const
    {
      dii::DataOut<dim> data_out;
      data_out.set_flags (dii::DataOutBase::VtkFlags(fe.degree)); // Since fe.degree is 2
      data_out.attach_dof_handler (dof_handler);
      data_out.add_data_vector (solution_u, "U");
      //data_out.add_data_vector (solution_v, "V");

        // --- Norm of U ---
      const unsigned int n_dofs  = solution_u.size();
      const unsigned int n_nodes = n_dofs / dim;
      dii::Vector<double> U_norm(n_dofs);

      for (unsigned int k = 0; k < n_nodes; ++k)
       {
          double sum2 = 0.0;
          for (unsigned int d = 0; d < dim; ++d)
          {
          unsigned int i = k*dim + d;
          sum2 += solution_u[i] * solution_u[i];
          }
          const double mag = std::sqrt(sum2);
          for (unsigned int d = 0; d < dim; ++d)
              U_norm[k*dim + d] = mag;

       }
      data_out.add_data_vector(U_norm, "U_norm");

      data_out.build_patches ();
      
      const std::string output_dir = "./vtk/";
      const std::string filename = output_dir +
                                  "waveDG_volsource-" +
                                  dii::Utilities::int_to_string (timestep_number, 3) +
                                  ".vtk";
      std::ofstream output (filename.c_str());
      data_out.write_vtk (output);
    }
  


  template <int dim>
   void waveDG<dim>::timestep_loop()
  {

    const double rho=param.rho;
    const double theta=param.theta;
     //intial values
    dii::AffineConstraints<double> constraints;
    constraints.close();
    
    dii::VectorTools::project (dof_handler, 
                               constraints,
                               qformula,
                               InitialValuesU<dim>(),
                               old_solution_u);

    dii::VectorTools::project (dof_handler,
                               constraints,
                               qformula,
                               InitialValuesV<dim>(),                       
                              old_solution_v);

    dii::Vector<double> tmp (solution_u.size());
    dii::Vector<double> forcing_terms (solution_u.size());
    //Source function terms

    // time calculations
   // const double min_cellsize= extreme_cellsize(mesh);
    const double min_cellsize = dii::GridTools::minimal_cell_diameter(mesh);
    std::cout << "hmin = " << min_cellsize <<std::endl;
    double time_step = calc_time_interval(min_cellsize, param.vp);

    const double total_time=param.tfactor*source_function.source_duration();
    double time = 0.0;

    std::cout <<"time_step:  " <<time_step << std::endl;
    std::cout << "   Total_time: " << total_time << std::endl<< std::endl;

    out << "hmin = " << min_cellsize <<std::endl;
    out <<"time_step:  " <<time_step << std::endl;
    out << "   Total_time: " << total_time << std::endl<< std::endl;

    for (time=time_step;
         time<=total_time;
         time+=time_step, ++timestep_number)
         {
   
            std::cout <<"timestep_number:  " <<timestep_number << std::endl;
            std::cout <<"current time:  " <<time << std::endl;

            out <<"timestep_number:  " <<timestep_number << std::endl;
            out <<"current time:  " <<time << std::endl;

          //***Solving for u**
          // Right hand side system (system_rhs)

          //U(n-1) terms
          mass_matrix.vmult (system_rhs, old_solution_u); //rhs= M*U(n-1)

          stiffness_matrix.vmult (tmp, old_solution_u); //tmp=A*U(n-1)
          system_rhs.add (-theta * (1-theta) * time_step * time_step/rho, tmp);// rhs=rhs+ factor*tmp

          // V(n-1) terms
          mass_matrix.vmult (tmp, old_solution_v); //tmp = M*V(n-1)
          system_rhs.add (time_step, tmp);// rhs=rhs+dt*tmp


          //Include the source
          if (time <= source_function.source_duration())
          {
           assemble_source_term (time);
           //forcing_terms = tmp;
           forcing_terms=source_term;
           forcing_terms *= theta * time_step/rho; //forcing terms = theta*dt* S(time)
          
           // At  time= time -dt
           source_term = 0.0; 
           assemble_source_term(time-time_step);                                             
           //forcing terms = forcing_terms+ (1-theta)*dt* S(time-dt
           forcing_terms.add ((1-theta) * time_step/rho, source_term);

           //Final rhs:
           system_rhs.add(theta * time_step, forcing_terms);
          }
          else
           forcing_terms =0.0;

          //matrix_u (left matix) : matrix_u * Un = system_rhs
          matrix_u.copy_from (mass_matrix);
          matrix_u.add (theta * theta * time_step * time_step/rho, stiffness_matrix);
          solve_u ();
          
          //**Solving for v**
           // Right hand side system (system_rhs)
           //Un terms
          stiffness_matrix.vmult (system_rhs, solution_u); //rhs=A*Un
          system_rhs *= -theta * time_step/rho; //rhs=factor*rhs

          //U(n-1) terms

          stiffness_matrix.vmult (tmp, old_solution_u); //tmp=A*U(n-1)
          system_rhs.add (-time_step * (1-theta)/rho, tmp);// rhs=factor*tmp
          
          //V(n-1)terms
          mass_matrix.vmult (tmp, old_solution_v); 
          system_rhs += tmp;

          //Final rhs
          system_rhs += forcing_terms;

          //matrix_v
          matrix_v.copy_from (mass_matrix);

          solve_v ();
          
          output_results ();
      
          old_solution_u = solution_u;
          old_solution_v = solution_v;
         }
  }

template<int dim>
  void waveDG<dim>::run()
  {
    setup_system();
    assemble_system();
    add_DGfluxes();
    timestep_loop();

  }

