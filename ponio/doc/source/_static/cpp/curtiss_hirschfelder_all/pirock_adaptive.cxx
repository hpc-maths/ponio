auto method = ponio::runge_kutta::pirock::pirock<1, true>(
    ponio::runge_kutta::pirock::beta_0<double>(),
    eig_computer,
    ponio::shampine_trick::shampine_trick<decltype( y_0 )>() );
method.abs_tol( 1e-8 ).rel_tol( 1e-6 );

auto method_DA = ponio::runge_kutta::pirock::pirock_DA<1, true>(
    ponio::runge_kutta::pirock::beta_0<double>(), eig_computer );
method_DA.abs_tol( 1e-8 ).rel_tol( 1e-6 );
