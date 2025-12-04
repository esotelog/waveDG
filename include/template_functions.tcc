template <int dim>
  Source<dim>::Source(const Parameters  & param_ ):
  dii::Function<dim>(dim),
  param(param_),
  fo(param_.fo),
  source_rad(param_.source_rad),
  stf_type(param_.stf_type),
  M11(param_.M11), M12(param_.M12), M22(param_.M22),
  loc_x(param_.loc_x), loc_y(param_.loc_y), loc_z(param_.loc_z),
  source_pos(get_source_position(param))
  { 
    std::cout << " Source position: " << source_pos << std::endl;
  }

  template <int dim>
  dii::Point<dim> Source<dim>::get_source_position( const Parameters & prm) 
  {
    const double  loc_x = prm.loc_x;
    const double  loc_y = prm.loc_y;
    const double  loc_z = prm.loc_z;
    
    dii::Point<dim> p;
    std::array<double, dim> coords;
    const int x=0, y=1, last=-1;

    if constexpr (dim == 2)
      {
        coords[0] =Mesh_operations<dim>::convert_coord(prm, x, loc_x);
        coords[1] =Mesh_operations<dim>::convert_coord(prm, last, loc_y);
      }
    else if constexpr (dim == 3)
      {
        coords[0] = Mesh_operations<dim>::convert_coord(prm, x, loc_x);
        coords[1] = Mesh_operations<dim>::convert_coord(prm, y, loc_y);
        coords[2] = Mesh_operations<dim>::convert_coord(prm, last, loc_z);
      }
    else
      {
        static_assert(dim == 2 || dim == 3, "Unsupported dimension");
      }

    for (unsigned int d = 0; d < dim; ++d)
        p[d] = coords[d];  // assign only existing dimensions

    return p;

  }

template <int dim>
  dii::SymmetricTensor<2, dim> Source<dim>::get_MT() const
  {
     dii::SymmetricTensor<2, dim> tmp;
     tmp.clear();  
         // Diagonal terms
          // Diagonals
    tmp[0][0] = M11;
    tmp[1][1] = M22;

    // Off-diagonals
    tmp[0][1] = M12;
    tmp[1][0] = M12;  // MUST BE EXPLICIT

    return tmp;

  }

template <int dim>
    double Source<dim>::source_duration() const
    {
        return 2/fo;
    }

template <int dim>
    double Source<dim>::source_time(const double & t )const
    {
       const double to = 1.0/fo;
       const double pi = dii::numbers::PI;
       const double f2 = pi*pi*fo*fo;
       const double time2 = (t-to)*(t-to);
       
       return 1.0-2.0*f2*time2*std::exp(-f2*time2);
    }

template <int dim>
    double Source<dim>::source_space(const dii::Point<dim> & p)const
    { 
      const double pi = dii::numbers::PI;
      const double c  = 1.0/ (std::pow( std::sqrt(pi), dim));
      const double r2=source_rad*source_rad;
      const double d=source_pos.distance(p);

      return c*std::exp(- d*d/r2); 
    }
    
template <int dim>
    double Source<dim>::value(const dii::Point<dim>  & p,
                              const unsigned int component) const
    { 
      (void) component;
      Assert (component == 0, dii::ExcIndexRange(component, 0, 1));

      const double t = this->get_time();
      const double d = source_pos.distance(p);
      const double f=1.5;
      const double r =f*source_rad;

      if (t > source_duration() || d > r)
        return 0.0;

      return source_time(t) * source_space(p);
    }

template <int dim>
    std::vector<typename dii::DoFHandler<dim>::active_cell_iterator>
    Source<dim>::find_source_cells(const dii::DoFHandler<dim> & dof_handler) const
    {   
        const double factor = 2.0;
        std::vector<typename dii::DoFHandler<dim>::active_cell_iterator> source_cells;

        for (const auto &cell : dof_handler.active_cell_iterators())
        {
         // cell diameter
         const double h = cell->diameter();

            // compute safe cutoff distance
         const double cutoff = factor * source_rad + 0.5 * h;

         // include cell if center is within cutoff
         if (cell->center().distance(source_pos) <= cutoff)
          {
            source_cells.push_back(cell);
          }
        }

        return source_cells;
    }

template <int dim>
   Mesh_operations<dim>::Mesh_operations(const Parameters & param_):
    param(param_),
    vs (param_.vs), 
    vp(param_.vp),
    meshscaling(param_.meshscaling), 
    wavesamples(param_.nsamples), 
    sourcesampling(param_.sourcesampling), 
    nlayers(param_.nlayers),
    fo(param_.fo), 
    source_rad(param_.source_rad),
    boundary_points(get_boundary_points()),
    meshsize(calc_meshsize(param))
    {}
    
template <int dim>
   double Mesh_operations<dim>::calc_meshsize(const Parameters & param)
   {
    const double vp   = param.vp;
    const double fo   = param.fo;
    const double meshscaling = param.meshscaling;
    const double lambda_p = vp / fo;
    const double msize = std::ceil(meshscaling * lambda_p);
    return msize;
   }

  template <int dim>
   std::vector<dii::Point<dim>> Mesh_operations<dim>::get_boundary_points() const 
   { 
    std::vector<dii::Point<dim>> bpoints(2);
    const double msize = calc_meshsize(param);
    
     if constexpr ( dim==2)
      { 
        bpoints[0]=dii::Point<dim>(0.0, 0.0);
        bpoints[1]=dii::Point<dim>(msize, -msize);
      }
     
    else if constexpr ( dim==3)
      { 
        bpoints[0]=dii::Point<dim>(0.0, 0.0, 0.0);
        bpoints[1]=dii::Point<dim>(msize, msize, -msize);
      
      }

    else
      {
         static_assert(dim == 2 || dim == 3, "Unsupported dimension.");
      }
    return bpoints;
   }

  template <int dim>
   double Mesh_operations<dim>::convert_coord( const Parameters &prm,
                                               const int & coord, 
                                               const double &coord_value)
   {
    const double meshsize =calc_meshsize(prm);

    double tmp_value=coord_value*meshsize;

    if (coord == 0)
        return tmp_value;

    if constexpr (dim == 2)
    {
        if (coord == 1 || coord == -1)
            return -tmp_value;
    }
    else if constexpr (dim == 3)
    {
        if (coord == 1)
            return tmp_value;
        if (coord == 2 || coord == -1)
            return -tmp_value;
    }
    else
    {
        static_assert(dim == 2 || dim == 3, "Unsupported dimension");
    }

    throw std::runtime_error("Unsupported coordinate value");
  
   }



template <int dim>
   void Mesh_operations<dim>::mesh_ufine(dii::Triangulation<dim> & mesh) const 
   {
    const double lambda_s = vs/fo;
    const double h_wave = lambda_s/wavesamples;
    const double h_source = 2.0 * source_rad / sourcesampling;

    const double h=std::min(h_wave,h_source);

    const unsigned int nrefine = static_cast<unsigned int> ( std::ceil(std::log2(meshsize/h)) );

    mesh.clear();
    dii::GridGenerator::hyper_rectangle(mesh, boundary_points[0], boundary_points[1]) ;
    mesh.refine_global(nrefine);
   }

template <int dim>
   void Mesh_operations<dim>::mesh_create(dii::Triangulation<dim> & mesh) const 
   {
     const double lambda_s = vs/fo;
     const double h = lambda_s/wavesamples;
     const unsigned int nrefine = static_cast<unsigned int> ( std::ceil(std::log2(meshsize/h)) );
     mesh.clear();
     dii::GridGenerator::hyper_rectangle(mesh, boundary_points[0], boundary_points[1]) ;
     mesh.refine_global(nrefine);
     
   }

template <int dim>
  void Mesh_operations<dim>::source_refine(dii::Triangulation<dim> & mesh) const 
  {
   const dii::Point<dim> source_pos = Source<dim>::get_source_position(param);
    const double factor =2.0;
    const double target_h = 2.0 * source_rad / sourcesampling;

    while (true)
   {
     bool flag_refine= false;
     for (auto &cell : mesh.active_cell_iterators())
     {
       double h = cell->diameter();             // <--- h declared first
       double d = cell->center().distance(source_pos);

       const double fine_region = factor * source_rad + 0.5 * h;  // <--- now h exists

       if (h > target_h)
       {
        // Inner zone + safety ring
        if (d <= fine_region)
          {
            cell->set_refine_flag();
            flag_refine = true;
          }
        else
          {
            // Transition layers
            for (int k = 1; k <= nlayers; ++k)
             {
                double upper = fine_region + 2.0 * h * k;
                if (d <= upper)
                {
                    cell->set_refine_flag();
                    flag_refine = true;
                    break;
                }
             }
           }
        }
      }
       if (flag_refine)
            mesh.execute_coarsening_and_refinement();
        else
            break;
    }

   }
   
template <int dim>
  DG_utilities<dim>::DG_utilities(const Parameters & param_):
    mesh_op(param_),
    fcoord(mesh_op.convert_coord(-1,param_.yfrac)),
    vp(param_.vp),
    vs(param_.vs),
    rho(param_.rho),
    R(param_.penalty)
   {}


   template <int dim>
void DG_utilities<dim>::face_flux(const diiM::DoFInfo<dim> &dofi,
                                  const diiM::DoFInfo<dim> &dofj,
                                  const diiM::IntegrationInfo<dim> &info)
{
  const unsigned int n_plus  = dofi.n_dofs();
  const unsigned int n_minus = dofj.n_dofs();
  const unsigned int N       = n_plus + n_minus;
  const unsigned int n_q     = info.n_quadrature_points_face();

  dii::FullMatrix<double> M(N, N);
  M = 0;

  const auto &fe_plus  = dofi.fe_values();
  const auto &fe_minus = dofj.fe_values();

  const dii::SymmetricTensor<4,dim> C = get_stiffness_tensor<dim>(vp,vs,rho);
  const double S   = -1.0;

  const double h_plus  = dofi.fe_values().get_cell()->diameter();
  const double h_minus = dofj.fe_values().get_cell()->diameter();
  const double h_face  = (2.0*h_plus*h_minus)/(h_plus + h_minus);
  const double alpha   = vp*vp*rho; // simple impedance proxy; could be max of sides
  const double eta     = R*alpha / h_face;

  dii::FEInterfaceValues<dim> fe_iv(dii::StaticMappingQ1<dim>::mapping,
                    fe_plus.get_fe(),
                    info.face_quadrature(),
                    dii::update_values |
                    dii::update_gradients |
                    dii::update_normal_vectors |
                    dii::update_JxW_values);

  const auto &cell_plus  = fe_plus.get_cell();
  const auto &cell_minus = fe_minus.get_cell();
  const unsigned int f_plus = dofi.face_number();

  fe_iv.reinit(cell_plus, cell_minus, f_plus);

  for (unsigned int q = 0; q < n_q; ++q)
  {
    const dii::Tensor<1,dim> n_plus_vec  = fe_iv.normal(q);
    const dii::Tensor<1,dim> n_minus_vec = -n_plus_vec;
    const double w = fe_iv.JxW(q);

    std::vector<double> t(N);
    std::vector<double> jump_v(N), jump_u(N);

    for (unsigned int i = 0; i < n_plus; ++i)
    {
      const unsigned int comp_i = fe_plus.get_fe().system_to_component_index(i).first;
      const dii::Tensor<1,dim> grad_plus_i = 
      fe_iv.shape_grad_component(dii::FEInterfaceValues<dim>::InterfaceSide::plus, i, q, comp_i);
      dii::SymmetricTensor<2,dim> eps_i;
      for (unsigned int a=0; a<dim; ++a)
      {
        eps_i[a][a] = grad_plus_i[a];
        for (unsigned int b=a+1; b<dim; ++b)
          eps_i[a][b] = 0.5*(grad_plus_i[b] + grad_plus_i[a]);
      }
      t[i] = (C * eps_i * n_plus_vec)[comp_i];

      const double phi_plus_i =
       fe_iv.shape_value_component(dii::FEInterfaceValues<dim>::InterfaceSide::plus, i, q, comp_i);
      jump_v[i] = phi_plus_i;   
      jump_u[i] = phi_plus_i;   
    }

    for (unsigned int j = 0; j < n_minus; ++j)
    {
      const unsigned int comp_j = fe_minus.get_fe().system_to_component_index(j).first;
      const dii::Tensor<1,dim> grad_minus_j = 
      fe_iv.shape_grad_component(dii::FEInterfaceValues<dim>::InterfaceSide::minus, j, q, comp_j);
      dii::SymmetricTensor<2,dim> eps_j;
      for (unsigned int a=0; a<dim; ++a)
      {
        eps_j[a][a] = grad_minus_j[a];
        for (unsigned int b=a+1; b<dim; ++b)
          eps_j[a][b] = 0.5*(grad_minus_j[b] + grad_minus_j[a]);
      }
      t[n_plus + j] = (C * eps_j * n_minus_vec)[comp_j];

      const double phi_minus_j = fe_iv.shape_value_component(dii::FEInterfaceValues<dim>::InterfaceSide::minus, j, q, comp_j);
      jump_v[n_plus + j] = -phi_minus_j; 
      jump_u[n_plus + j] = -phi_minus_j; 
    }

    for (unsigned int i = 0; i < N; ++i)
      for (unsigned int j = 0; j < N; ++j)
      {
        M(i,j) += -0.5 * (t[i] * jump_v[j]) * w;
        M(i,j) +=  eta * (jump_u[i] * jump_v[j]) * w;
        M(i,j) +=  S*0.5 * (t[j] * jump_u[i]) * w;
      }
  }

  dofi.distribute_local_to_global(M);
}

template <int dim>
void DG_utilities<dim>::face_flux_uniform(const diiM::DoFInfo<dim> &dofi,
                                         const diiM::DoFInfo<dim> &dofj,
                                         const diiM::IntegrationInfo<dim> &info)
{
    const unsigned int n_plus  = dofi.n_dofs();
    const unsigned int n_minus = dofj.n_dofs();
    const unsigned int N       = n_plus + n_minus;
    const unsigned int n_q     = info.n_quadrature_points_face();

    dii::FullMatrix<double> M(N, N);
    M = 0;

    const auto &fe_plus  = dofi.fe_values();
    const auto &fe_minus = dofj.fe_values();

    const dii::SymmetricTensor<4,dim> C = get_stiffness_tensor<dim>(vp,vs,rho);

    const double S   = -1.0;          // nonsymmetric form
      // your penalty parameter

    double face_size  = dofi.fe_values().get_cell()->face(dofi.face_number()).measure();
    double face_size_minus = dofj.fe_values().get_cell()->face(dofj.face_number()).measure();
    double face_size_avg = 0.5 * (face_size + face_size_minus);
    const double eta=R*vp*vp*rho/face_size_avg;

    for (unsigned int q = 0; q < n_q; ++q)
    {
        const dii::Tensor<1,dim> n_plus_vec = dofi.normal_vector(q);
        const dii::Tensor<1,dim> n_minus_vec = -n_plus_vec ;
        const double w = info.JxW_face(q);

        std::vector<double> t(N);
        std::vector<double> jump_v(N), jump_u(N);

                // Precompute tractions (scalar per DoF, component-wise)
        // + side traction contributions
        for (unsigned int i = 0; i < n_plus; ++i)
        {
            const unsigned int comp_i = fe_plus.get_fe().system_to_component_index(i).first;
            const auto eps_i = get_strain_comp(fe_plus, i, q); 
            t[i] = (C * eps_i * n_plus_vec)[comp_i];
        }

        // - side traction contributions
        for (unsigned int i = 0; i < n_minus; ++i)
        {
            const unsigned int comp_i = fe_minus.get_fe().system_to_component_index(i).first;
            const auto eps_i = get_strain_comp(fe_minus, i, q);
            t[n_plus + i] = (C * eps_i * n_minus_vec)[comp_i];
        }

         // jumps: component-wise (k runs over plus then minus local dofs)
         // + side jumps
         for (unsigned int i = 0; i < n_plus; ++i)
         {
           const unsigned int comp = fe_plus.get_fe().system_to_component_index(i).first;

           // Step 74 style: difference across the face for the same component
           jump_v[i] = fe_plus.shape_value_component(i, q, comp)
              - fe_minus.shape_value_component(i, q, comp);

          jump_u[i] = jump_v[i]; // symmetric DG
         }

        // - side jumps
        for (unsigned int j = 0; j < n_minus; ++j)
        {
         const unsigned int comp = fe_minus.get_fe().system_to_component_index(j).first;

         jump_v[n_plus + j] = fe_minus.shape_value_component(j, q, comp)
                       - fe_plus.shape_value_component(j, q, comp);

         jump_u[n_plus + j] = jump_v[n_plus + j];
        }

       //assemble
        for (unsigned int i = 0; i < N; ++i)
        for (unsigned int j = 0; j < N; ++j)
        { 

            // --- Term 1 ---
            M(i,j) += -0.5 * (t[i] * jump_v[j]) * w;

            // --- Term 2 ---
            M(i,j) += eta * (jump_u[i] * jump_v[j]) * w;

            // --- Term 3 (S = -1) ---
            M(i,j) += S*0.5 * (t[j] * jump_u[i]) * w;
        }
    }

    dofi.distribute_local_to_global(M);
}

template <int dim>
  void DG_utilities<dim>::operator()(const diiM::DoFInfo<dim> &dofi,
                                  const diiM::DoFInfo<dim> &dofj,
                                  const diiM::IntegrationInfo<dim> &info)
  {
    face_flux(dofi,dofj, info);
  }

template <int dim>
  std::vector <dii::Point<dim>> DG_utilities<dim>::endpoints_DG() const
    {
      std::vector <dii::Point<dim>>points (2);
      const double msize=mesh_op.meshsize;
      const double ival=0.1*msize;
      const double eval= 0.9*msize;
    
        if constexpr ( dim==2)
        { 
          points[0]=dii::Point<dim>(ival, fcoord);
          points[1]=dii::Point<dim>(eval, fcoord);
        }
     
        else if constexpr ( dim==3)
        { 
          points[0]=dii::Point<dim>(ival, ival, fcoord);
          points[1]=dii::Point<dim>(eval, eval, fcoord);    
        }

        else
        {
          static_assert(dim == 2 || dim == 3, "Unsupported dimension.");
        }
      return points;
    
    }
template <int dim>
  void DG_utilities<dim>::DG_face_cells(const dii::DoFHandler<dim> &dof_handler,
                                        std::vector<typename dii::DoFHandler<dim>::active_cell_iterator> &cells_lower,
                                        std::vector<typename dii::DoFHandler<dim>::active_cell_iterator> &cells_upper,
                                        std::vector<typename dii::DoFHandler<dim>::face_iterator> &faces,
                                        double & ff_coord) const
  {
    Assert(dim == 2, dii::ExcNotImplemented());

    cells_lower.clear();
    cells_upper.clear();
    faces.clear();
  
    std::vector<dii::Point<dim>> vpoints = endpoints_DG();
    dii::Point<dim> p1(vpoints[0]), p2(vpoints[1]);

    const double y0 = p1[1];
    const double x_min = std::min(p1[0], p2[0]);
    const double x_max = std::max(p1[0], p2[0]);

    // STEP 1 — collect all cells intersected by the horizontal line
    std::vector<typename dii::DoFHandler<dim>::active_cell_iterator> corridor_cells;
    for (const auto &cell : dof_handler.active_cell_iterators())
    {
        const auto bb = cell->bounding_box().get_boundary_points();

        const double x0c = bb[0][0];
        const double x1c = bb[1][0];
        const double yb  = bb[0][1];
        const double yt  = bb[3][1];

        const double eps = 1e-12;

        // skip if horizontal line (y=y0) does not intersect the vertical span of cell
         if (yb >= y0 - eps)
            continue;

        // skip if horizontally outside
        if (x1c < x_min || x0c > x_max)
            continue;

        corridor_cells.push_back(cell);
    }   
     // STEP 2 — sort left → right
    std::sort(corridor_cells.begin(), corridor_cells.end(),
              [](const auto &c1, const auto &c2) {
                  return c1->center()[0] < c2->center()[0];
              });
    // STEP 3 — extract *upper* interior faces
    bool y_set = false;

    for (const auto &cell : corridor_cells)
    {
        double max_y = -std::numeric_limits<double>::max();
        unsigned int f_top = dii::numbers::invalid_unsigned_int;

        // find face with maximum y
        for (unsigned int f = 0; f < dii::GeometryInfo<2>::faces_per_cell; ++f)
        {
            const double fy = cell->face(f)->center()[1];
            if (fy > max_y)
            {
                max_y = fy;
                f_top = f;
            }
        }

                auto face = cell->face(f_top);

        Assert(!face->at_boundary(),
               dii::ExcMessage("Top face is unexpectedly on the boundary."));

        auto neighbor = cell->neighbor(f_top);

        Assert(neighbor.state() == dii::IteratorState::valid,
               dii::ExcMessage("Top face has no interior neighbor."));

        cells_lower.push_back(cell);
        cells_upper.push_back(neighbor);
        faces.push_back(face);

        if (!y_set)
        {
            ff_coord = max_y;
            y_set = true;
        }
    }

  }

template <int dim>
  InitialValuesU<dim>::InitialValuesU():
  dii::Function<dim>(dim)
  {}

template <int dim>
  void InitialValuesU<dim>::vector_value(const dii::Point<dim> & /*p*/,
                                        dii::Vector<double> &values) const 
  {
    AssertDimension(values.size(), dim);
    values = 0.0;

  }

  
template <int dim>
  InitialValuesV<dim>::InitialValuesV():
  dii::Function<dim>(dim)
  {}

template <int dim>
  void InitialValuesV<dim>::vector_value(const dii::Point<dim> & /*p*/,
                                        dii::Vector<double> &values) const 
  {
    AssertDimension(values.size(), dim);
    values = 0.0;

  }


template <int dim>
dii::SymmetricTensor<4, dim> get_stiffness_tensor(const double & vp,
                                                  const double & vs,
                                                  const double & rho)
 {
   const double mu =vs*vs*rho;
   const double lambda =rho*vp*vp - 2*mu;

   dii::SymmetricTensor<4, dim> tmp;
      for (unsigned int i = 0; i < dim; ++i)
        for (unsigned int j = 0; j < dim; ++j)
          for (unsigned int k = 0; k < dim; ++k)
            for (unsigned int l = 0; l < dim; ++l)
              tmp[i][j][k][l] = (((i == k) && (j == l) ? mu : 0.0) +
                                 ((i == l) && (j == k) ? mu : 0.0) +
                                 ((i == j) && (k == l) ? lambda : 0.0));
      return tmp;
 }

template <int dim>
  dii::SymmetricTensor<2, dim> get_strain(const dii::FEValues<dim> &fe_values,
                                     const unsigned int & shape_func,
                                     const unsigned int  & q_point)
  {
     dii::SymmetricTensor<2, dim> tmp;
     for (unsigned int i = 0; i < dim; ++i)
        tmp[i][i] = fe_values.shape_grad_component(shape_func, q_point, i)[i];
     
      for (unsigned int i = 0; i < dim; ++i)
        for (unsigned int j = i + 1; j < dim; ++j)
          tmp[i][j] =
            (fe_values.shape_grad_component(shape_func, q_point, i)[j] +
             fe_values.shape_grad_component(shape_func, q_point, j)[i]) /
            2;
  
      return tmp;
  }

  template <int dim>
  dii::SymmetricTensor<2, dim> get_strain_comp(const dii::FEValues<dim> &fe_values,
                                              const unsigned int & shape_index,
                                              const unsigned int  & q_point)
  {
    // Identify the component of this vector-valued basis function
    const unsigned int comp = fe_values.get_fe().system_to_component_index(shape_index).first;

    dii::SymmetricTensor<2,dim> eps;

    // Gradient of the comp-th component of the shape function
    const dii::Tensor<1,dim> grad_phi =
        fe_values.shape_grad_component(shape_index, q_point, comp);

   
    // Fill only rows/columns involving the same component
    for (unsigned int i = 0; i < dim; ++i)
    {
        if (i == comp)
            eps[i][i] = grad_phi[i]; // normal strain for this component

        for (unsigned int j = i+1; j < dim; ++j)
        {
            if (i == comp)
                eps[i][j] = 0.5 * grad_phi[j];   // mixed strain
            else if (j == comp)
                eps[i][j] = 0.5 * grad_phi[i];
            else
                eps[i][j] = 0.0; // no contribution from this DOF

        }
    }

    return eps;
}
