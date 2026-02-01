function [ t, y ] = rk4 ( dydt, tspan, y0, n )

%*****************************************************************************80
%
%% rk4() approximates an ODE using a Runge-Kutta fourth order method.
%
%  Licensing:
%
%    This code is distributed under the MIT license.
%
%  Modified:
%
%    22 April 2021
%
%  Author:
%
%    John Burkardt
%
%  Input:
%
%    function handle dydt: a function that evaluates the right hand side.
%
%    real tspan(2): contains the initial and final times.
%
%    real y0(m): a vector containing the initial condition.
%
%    integer n: the number of steps to take.
%
%  Output:
%
%    real t(n+1), y(n+1,m): the times and solution values.
%

%
%  Ensure y0 is a COLUMN vector for consistency with mathematical convention.
%
  y0 = y0(:);

  m = size ( y0, 1 );
  t = zeros ( n + 1, 1 );
  y = zeros ( m, n + 1 );

  tfirst = tspan(1);
  tlast = tspan(2);
  dt = ( tlast - tfirst ) / n;
  dt_half = dt / 2.0;
  dt_over_6 = dt / 6.0;

  t(1,1) = tspan(1);
  y(:,1) = y0;

  for i = 1 : n

    t_i = t(i,1);
    y_i = y(:,i);

    f1 = dydt ( t_i,           y_i );
    f2 = dydt ( t_i + dt_half, y_i + dt_half * f1 );
    f3 = dydt ( t_i + dt_half, y_i + dt_half * f2 );
    f4 = dydt ( t_i + dt,      y_i + dt * f3 );

    t(i+1,1) = t_i + dt;
    y(:,i+1) = y_i + dt_over_6 * ( f1 + 2.0 * f2 + 2.0 * f3 + f4 );

  end

  return
end

