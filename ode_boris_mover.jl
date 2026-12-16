using LinearAlgebra
include("constants.jl")


function ode_boris_mover_mfp(n_mfp, r0, v0, q, m, Bin!, sigma, densityf, ne_int, Te_int; trace = false, nPerGyro = 20)#; OPS = [])
  # returns:
  #   state:  0=failure, 
  #           1=regular completion until n_mfp is reached, 
  #           2=particle is outgoing and above max_altitude
  #           3=particle has reached earths surface
  #           -1 = undef
  #   r: particle position
  #   v: particle velocity
  #   t: particle time, starting with t=0 at r0v0
  # Boris Mover adapted
  #   - independent variable is number of mean free paths of a particle instead of time
  #   - include ionization cross sections of N2, O2, O and densities for mean free path calculations
  #   - removed electric field

  #dOPS = (nPerGyro = 20,
  #        wMax = 0,
  #        max_altitude = [],
  #        trace = false,
  #        i_save = 1 #save every 191st iteration 
  #        );

  
  #if OPS != [] #if nargin > 7
  #  dOPS = (; dOPS..., OPS...) #merge_structs(dOPS,OPS);
  #end

  #nPerGyro = dOPS.nPerGyro;
  #wMax = dOPS.wMax;
  #trace = dOPS.trace;
  #i_save = dOPS.i_save;
  #max_altitude = dOPS.max_altitude

  wMax = 0;
  i_save = 1;
  max_altitude = 61e4;

  #if max_altitude == []
    #max_altitude = densityf.nN2_ip.heights[end]
  #  max_altitude = 61e4
  #end

  if trace
    ## Start assigning tracing variables:
    rvt = zeros((7, 1000)) #rv[6,numel(t)] = 0;
    rvt[:,1] = [r0; v0; 0]
    it_current = 0
  end
  
  # Initialize the particle position and velocity:
  r = copy(r0); #v0[1:3];
  v = copy(v0); # copy so in-place updates never mutate the caller's v0
  #r = rvt[1:3,1];
  #v = rvt[4:6,1];
  Ekin = E_ev(norm(v))
  cross_sections = sigma(Ekin)


  # Starting time:
  #total_path = 0
  t_running = zero(Float64)
  td_factor = 1 ./ nPerGyro;
  mfp_running = zero(Float64)
  Dt_prev = zero(Float64)   # previous time step, 0 = no step yet

  B = zeros(3)

  while mfp_running < n_mfp
    Bin!(B, r);

    ## Update the increment in time
    #  to ensure nice trajectories along the track use 1 20th (or
    #  what value we give the parameter: nPerGyro) of a gyro-period,
    #  or the time to the next requested time for output.
    #  
    #  Start with the gyro-frequency:
    w_c = abs(q*norm(B)/m);
    Dt = td_factor/(max(w_c,wMax)/2/pi);#t[i_next]-t_running);
    
    ## Then the Boris-scheme:
    #   h  = q'*B,  s = 2h/(1+|h|^2)
    #   u' = u + (u + u x h) x s,   v_{k+1/2} = u',   r += v*Dt
    # written out in components to avoid any temporary arrays
    # Phase correction: the standard q' = Dt*q/(2m) gives |h| = w_c*Dt/2, and the velocity turns
    # by 2*atan(|h|) per step (0.8% too little at nPerGyro = 20). Scaling q' by tan(|h|)/|h|
    # makes |h| = tan(w_c*Dt/2), so it turns by exactly w_c*Dt. Still a pure rotation, so energy
    # is conserved exactly. Keep in sync with boris_dt_h below.
    # Time centring: v_{k-1/2} -> v_{k+1/2} spans half of the previous and half of the next step,
    # so the velocity turns over Dt_rot = (Dt_prev + Dt)/2, not Dt. Dt follows the local B and
    # oscillates over each gyration; using Dt here gave a steady drift of the gyrocenter in the
    # meridian plane (~1 mm from 600 km to the surface). Rounding Dt instead does not help: every
    # jump between rounded values kicks the gyrocenter. First step: Dt_prev = Dt.
    if Dt_prev == 0
      Dt_prev = Dt
    end
    Dt_rot = (Dt_prev + Dt)/2
    #q_prime = Dt*q/(2*m)
    #h_mag = w_c*Dt/2
    q_prime = Dt_rot*q/(2*m)
    h_mag = w_c*Dt_rot/2
    q_prime = q_prime * tan(h_mag)/h_mag
    hx, hy, hz = q_prime*B[1], q_prime*B[2], q_prime*B[3]
    sf = 2/(1 + hx*hx + hy*hy + hz*hz)
    sx, sy, sz = sf*hx, sf*hy, sf*hz

    ux, uy, uz = v[1], v[2], v[3]
    # t = u + u x h
    tx = ux + (uy*hz - uz*hy)
    ty = uy + (uz*hx - ux*hz)
    tz = uz + (ux*hy - uy*hx)
    # u' = u + t x s  (= v_halfstep = v)
    v[1] = ux + (ty*sz - tz*sy)
    v[2] = uy + (tz*sx - tx*sz)
    v[3] = uz + (tx*sy - ty*sx)

    r[1] += v[1]*Dt
    r[2] += v[2]*Dt
    r[3] += v[3]*Dt
    Dt_prev = Dt

    t_running = t_running + Dt;

    if trace
      it_current = it_current + 1
      if it_current % i_save == 0     #-1 such that first iteration gets saved
        ind = Int(it_current/i_save)+1
        rvt[:,ind] = [r[:]; v[:]; t_running]
        """
        println(string(cross_sections))
        println(string(dr_mfp))
        println(string(Dt))
        println(string(lam))
        println(string(v))
        println(string(it_current))
        println(string(t_running))
        println(string(mfp_running))
        println(" ")
        """
        if size(rvt, 2) == ind
          rvt = hcat(rvt, zeros((7, 1000)))
        end
      end
    end

    # add up path segments
    #total_path = total_path + norm(v)*Dt;

    # local mean freep path:
    alt = altitude(r)
    if alt < 0
      if trace
        ind = Int(floor(it_current/i_save)+1)
        return 3, rvt[1:3, 1:ind], rvt[4:6, 1:ind], rvt[7, 1:ind]
      else
        return 3, r, v, t_running
      end
    end
    if alt > max_altitude
      # dot(v, B) projects v on B, yielding v_par*norm(B)
      # this gets rid of v_perp
      # dot(B, r) projects B in r. r is by definition outwards, i.e. sign(dot(B, r)) < 0 for inward pointing B
      # if dot(v, B)*dot(B, r) > 0, the particle moves outwards
      if dot(v, B)*dot(B, r) > 0
        # if particle moves outwards, and crosses max_altitude,
        # return state 2, r, v, t
        if trace
          ind = Int(floor(it_current/i_save)+1)
          return 2, rvt[1:3, 1:ind], rvt[4:6, 1:ind], rvt[7, 1:ind]
        else
          return 2, r, v, t_running
        end
      else
        println("Altitude over maximum, velocity invards.")
        println("Altitude [m]: " * string(alt))
        if trace
          # if tracing is on, return state 0 (failure) and trace (rvt)
          ind = Int(floor(it_current/i_save)+1)
          return 0, rvt[1:3, 1:ind], rvt[4:6, 1:ind], rvt[7, 1:ind]
        else
          error("Altitude over maximum, velocity invards.")
          #if trace is off, verify if altitude is in interpolation range
          #@assert alt < densityf.nN2_ip.heights[end]
        end
      end
    end
    
    #local mean free path:
    #mfp = 1/sum(cross_sections .* densityf(alt))
    lam = sum(cross_sections .* densityf(alt))
    @assert !isnan(lam)    

    #path travelled in fractions of local mfp:
    dr_mfp = norm(v)*Dt * lam
    #dr_mfp = norm(v)*Dt / mfp

    #running sum of mfp
    mfp_running = mfp_running + dr_mfp

    # add electron electron energy loss
    Te_z = Te_int(alt)
    ne_z = ne_int(alt)
    Ee = 8.618e-5 * Te_z 
    dEdt = 2e-4 * ((ne_z/1e6)^0.97) / (Ekin^0.44) * (((Ekin - Ee)/(Ekin - (0.53 * Ee)))^2.36)
    E = Ekin - dEdt*Dt
    v .*= sqrt(E/Ekin)   # in-place scaling, no allocation
    Ekin = E
  end

  if trace
    ind = Int(it_current/i_save)+1
    return 1, rvt[1:3, 1:ind], rvt[4:6, 1:ind], rvt[7, 1:ind]
  else
    return 1, r, v, t_running
  end
end


"""
    boris_dt_h(B, q, m, nPerGyro; wMax = 0)

Time step `Dt` and rotation vector `h` that ode_boris_mover_mfp uses at the field `B`
(phase-corrected: |h| = tan(w_c*Dt/2), along q*B). Keep in sync with the mover.
Exact for the first step; later steps of the mover turn over the mean of the previous and the
current Dt, which differs only by the tiny change of B between two steps.
"""
function boris_dt_h(B, q, m, nPerGyro; wMax = 0)
  w_c = abs(q*norm(B)/m)
  Dt = (1/nPerGyro)/(max(w_c, wMax)/2/pi)
  h_mag = w_c*Dt/2
  h = (Dt*q/(2*m) * tan(h_mag)/h_mag) .* B
  return Dt, h
end


"""
    boris_gyrocenter(r, v_minus, Bin!, q, m, nPerGyro)

Gyrocenter of the Boris orbit through position `r` with the half-step velocity
`v_minus` = v_{-1/2}; exact for the Boris scheme in a uniform field.
One Boris velocity rotation at `r` gives v_{+1/2} (position is not stepped). With
v̄ = (v_{-1/2} + v_{+1/2})/2, tangent to the discrete orbit at `r`:
  gc = r - Dt (1 + |h|²)/(2|h|²) h × v̄
Geometry: the velocity turns by θ per step, tan(θ/2) = |h|; the positions lie on a circle of
radius R = v⊥ Dt/(2 sin(θ/2)), and |v̄| = v⊥ cos(θ/2), so R = Dt/sin(θ) |v̄|, with
1/sin(θ) = (1 + |h|²)/(2|h|). Valid for any h along B (standard or phase-corrected).
"""
function boris_gyrocenter(r, v_minus, Bin!, q, m, nPerGyro)
  B = zeros(3)
  Bin!(B, r)
  Dt, h = boris_dt_h(B, q, m, nPerGyro)
  h2 = dot(h, h)
  s = 2 .* h ./ (1 + h2)
  v_plus = v_minus .+ cross(v_minus .+ cross(v_minus, h), s)
  v_mean = (v_minus .+ v_plus) ./ 2
  return r .- (Dt*(1 + h2)/(2*h2)) .* cross(h, v_mean)
end


"""
    boris_exact_r0(gc0, v0, r0, Bin!, q, m, nPerGyro; n_iter = 3)

Start position whose Boris gyrocenter (see `boris_gyrocenter`) is exactly `gc0`, for the
half-step start velocity `v0` (unchanged). `r0` is the first guess. Solves gc0 = r0 - ρ(r0) by
the fixed-point iteration r0 = gc0 + ρ(r0); ρ depends on r0 only through B(r0), so this
converges to machine precision in 2-3 iterations.
"""
function boris_exact_r0(gc0, v0, r0, Bin!, q, m, nPerGyro; n_iter = 3)
  for _ in 1:n_iter
    r0 = gc0 .+ (r0 .- boris_gyrocenter(r0, v0, Bin!, q, m, nPerGyro))
  end
  return r0
end



function ode_boris_mover_mfp_backup(n_mfp, r0v0, q, m, Bin, sigma, densityf; wMax = [], OPS = [])
  # Boris Mover adapted
  #   - independent variable is number of mean free paths of a particle instead of time
  #   - include ionization cross sections of N2, O2, O and densities for mean free path calculations
  #   - removed electric field

  dOPS = (nPerGyro = 20,
          #event_fcn=[], 
          #StopAfterEvent = 1,
          i_save = 1 #save every 191st iteration 
          );

  """
  if OPS != [] #if nargin > 7
    dOPS = (; dOPS..., OPS...) #merge_structs(dOPS,OPS);
  end
  """

  nPerGyro = dOPS.nPerGyro;
  i_save = dOPS.i_save

  """
  if isempty(dOPS.event_fcn)
    hasEventFcn = false;
    rvt_e = [];
  else
    hasEventFcn = true;
    event_fcn = dOPS.event_fcn;
    iEvent = 1;
    r_prev = r0v0[1:3];
    v_prev = r0v0[4:6];
    StopAfterEvent = dOPS.StopAfterEvent;
    rvt_e = [];
  end
  """

  if isempty(wMax) #if nargin < 7 || isempty(wMax)
    wMax = 0;
  end

  ## Start assigning output variables:
  rvt = zeros((7, 1000)) #rv[6,numel(t)] = 0;
  rvt[:,1] = [r0v0; 0]
  
  # Initialize the particle position and velocity:
  r = r0v0[1:3];
  v = r0v0[4:6];
  #r = rvt[1:3,1];
  #v = rvt[4:6,1];
  Ekin = E_ev(norm(v))
  cross_sections = sigma(Ekin)


  # Starting time:
  #total_path = 0
  t_running = 0;
  it = 1;
  td_factor = 1 ./ nPerGyro;
  #t = 0:1:600
  mfp_running = 0

  while mfp_running < n_mfp
    B = Bin(r);

    ## Update the increment in time
    #  to ensure nice trajectories along the track use 1 20th (or
    #  what value we give the parameter: nPerGyro) of a gyro-period,
    #  or the time to the next requested time for output.
    #  
    #  Start with the gyro-frequency:
    w_c = abs(q*norm(B)/m);
    Dt = td_factor/(max(w_c,wMax)/2/pi);#t[i_next]-t_running);
    
    ## Then the Boris-scheme:
    q_prime = Dt*q/(2*m);
    h = q_prime*B;
    s = 2*h/(1+norm(h)^2);
    u = v;
    u_prime = u + cross( u + cross( u, h ), s);
    
    v_halfstep = u_prime;
    r = r + v_halfstep*Dt;
    v = v_halfstep;
    
    """
    if hasEventFcn
      EventHappened = event_fcn(t,r,v,E,B,r_prev,v_prev);
      if EventHappened
        rvt_e[iEvent].B = B;
        rvt_e[iEvent].E = E;
        rvt_e[iEvent].r = r;
        rvt_e[iEvent].v = v;
        rvt_e[iEvent].r_prev = r_prev;
        rvt_e[iEvent].v_prev = v_prev;
        rvt_e[iEvent].t = t_running;
        iEvent = iEvent + 1;
        if StopAfterEvent
          rvt = rvt[:,1:[i_next-1]];
          return [rvt, rvt_e]
        end
      end
      r_prev = r;
      v_prev = v;
    end
    """
    t_running = t_running + Dt;

    #assume path segments are short enough to be approximated by
    #total_path = total_path + norm(v)*Dt;

    #local mean freep path:
    alt = altitude(r)
    if isnan(densityf(alt)[1])
      println("Altitude [m]: " * string(alt))
      ind = floor(Int, it-1/i_save+1)
      return rvt[:, ind], 0, 0
      error("Density is nan. Check altitude range")
    end
    lam = sum(cross_sections .* densityf(alt))
    
    #mfp = 1/sum(sigma(Ekin) .* ns(alt))


    #path travelled in fractions of local mfp:
    dr_mfp = norm(v)*Dt * lam
    #f_mfp = norm(v)*Dt / mfp

    #running sum of mfp
    mfp_running = mfp_running + dr_mfp
    #println(string(it))
    #println(string(t_running))
    #println(string(mfp_running))
    # create t_save parameter
    
    
    if it-1 % i_save == 0   #it-1 so that first iteration is saved too
      ind = Int(it-1/i_save)+1
      rvt[:,ind] = [r[:];v[:];t_running]
      """
      println(string(cross_sections))
      println(string(dr_mfp))
      println(string(Dt))
      println(string(lam))
      println(string(v))
      println(string(it))
      println(string(t_running))
      println(string(mfp_running))
      println(" ")
      """
      if size(rvt, 2) == ind
        rvt = hcat(rvt, zeros((7, 1000)))
      end
    end
    
    it = it+1;
  end
  return r, v, t_running
  #last_ind = ceil(Int, it/i_save)
  #rvt[:,last_ind] = [r[:];v[:];t_running]
  #println(string(last_ind))
  #return [rvt[:, 1:last_ind], rvt_e, t_running]
end




function ode_boris_mover(t, r0v0, q, m, Ein, Bin; wMax = [], OPS = [])
    # ODE_BORIS_MOVER - charged particle equation-of-motion-solver in B and E-fields
    #   The ode_boris_mover integrates the equations of motion in
    #   magnetic and electrical fields with the Boris-mover scheme
    #   [e.g. 1].
    # 
    # Calling:
    #   rv, re = ode_boris_mover(t,r0v0,q,m,Ein,Bin[,wMax][,OPS])
    # Input:
    #   t    - time (s), double array [1 x n_t] for desired output
    #   r0v0 - initial particle position, double array [6 x 1] with the
    #          first 3 components for the position (m) and the last 3
    #          positions for the velocity (m/s). The velocities will be
    #          treated as the velocity at half the time-step before t0,
    #          that is no special treatment of the velocities at the
    #          initiation.
    #   q    - particle charge (C), scalar double
    #   m    - particle mass (kg), scalar double
    #   Ein  - electrical field (V/m), either a [3 x 1] array for a
    #          static uniform E-field or a function handle to a
    #          function f_E(t,r) returning a [3 x 1] electrical in
    #          position r at time t.
    #   Bin  - magnetic field (T), either a [3 x 1] array for a
    #          static uniform B-field or a function handle to a
    #          function f_B(t,r) returning a [3 x 1] electrical in
    #          position r at time t.
    #   wMax - maximum expected gyro-frequency, used to limit the
    #          time-step of the solver. Optional argument, defaults to
    #          zero, for which the time-step is controlled by the B-field at
    #          current position and the requested number of steps per
    #          gyro-orbit.
    #   OPS  - struct with options controlling the behaviour. Current fields
    #          are: 
    #          .nPerGyro: number of time-steps per gyro-period, defaults to 20
    #          .event_fcn: function-handle to events-function (change of
    #              direction in magnetic mirror, crossing some boundary, etc).
    #              The function should return 1 if the event has occurred
    #              between the one time-step and the next and have the call:
    #              event_fcn(t,r,v,E,B,r_prev,v_prev). The event-function will
    #              be called at each time-step of the boris-mover, that is at
    #              the the points the boris-mover steps, not the points that
    #              are requested for the resulting trajectory. This limits the
    #              precision of the event to T_gyro/nPerGyro. Further
    #              refinement by interpolation or focused integration will have
    #              to be done by the user, possibly in repeated calls to
    #              ode_boris_mover with the outputs in rv_e as initial
    #              conditions and a finer time-grid. Default: empty - no events
    #          .StopAfterEvent: true/false flag controlling whether to stop the
    #              integration after an event or continue. Defaults to 1.
    # Output:
    #  rv    - particle phase-space coordinates, double array [6 x n_t].
    #          The first 3 rows are the particle position (m), rows 4
    #          to 6 are the particle velocity (m/s),
    #  rv_e  - struct array with the parameters at times just after and before
    #          events. Fields are: r (position (m), [3 x 1] double array), v
    #          (velocity (m/s), [3 x 1] double array), E (E-field V/m, double
    #          array [3 x 1]), B  (B-field T, double array [3 x 1], these
    #          parameters are for the time-step just after the event, r_prev
    #          and v_prev - position and velocities from the previous
    #          time-step. If no events occurs an empty array is returned.
    #  OPS   - default options-struct, returned when function called without
    #          input arguments.
    # 
    # The equations of the Boris scheme are:
    #   x_{k+1}   = x_k + Dt*v_{k+1/2}
    #   v_{k+1/2} = u' + q' E_k
    #
    # with
    #
    #   u' = u + ( u + ( u x h ) ) x s
    #   u  = v_{k-1/2} + q'*E_k
    #   h  = q'*B_k
    #   s  = 2*h/( 1 + h^2 )
    #
    #   q' = Dt*(q/2m)
    # 
    # Example:
    #   # Physical constants and parameters
    # m_e = 9.1094e-31;        # electron mass (kg)
    # q_e = 1.6022e-19;        # electron charge (C)
    # B = 5e-5;                # Magnetic field strength (T)
    # w_e = (q_e*B/m_e);       # electron gyro-frequency
    # T_gyro = 1/(w_e/(2*pi)); # gyro-period
    # # Initial conditions and time-span
    # v_0    = (2*q_e*1/m_e).^(1/2); # velocity of 1 eV electron (m/s)
    # r_gyro = v_0/w_e;               # electron gyro-radius
    # t_out = LinRange(0,100*T_gyro,10001); # requested time-steps 
    # 
    # # ODE-integration:
    # rv, re = ode_boris_mover(t_out,[0;-r_gyro;0;v_0[1];0;0],-q_e,m_e,[0;0;0],[0;0;B]);
    # 
    # # Digestion of solution
    # using Statistics
    # r_c = mean(rv[1:3,:], dims=2); #center of 
    # using GLMakie
    # 
    # ##
    # 
    # f = Figure()
    # ax1 = Axis(f[1, 1],
    #    ylabel = "y-position (m)",
    #    xlabel = "x-position (m)",
    #    title = "X-Y trajectory 100 gyrations",
    #    ) #subplot(2,2,1)
    # lines!(ax1, rv[1,:], rv[2,:])
    # 
    # ax2 = Axis(f[1, 2],
    #    ylabel = "y-velocity (m/s)",
    #    xlabel = "x-velocity (m/s)",
    #    title = "v_x-v_y 100 gyrations",
    #    ) #subplot(2,2,3)
    # lines!(ax2, rv[4,:], rv[5,:])
    # 
    # r_max = maximum(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
    # r_min = minimum(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
    # r_g =   mean(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
    # ax3 = Axis(f[2, 1],
    #    ylabel = "(r_max - r_min)/r_g",
    #    xlabel = "time (s)",
    #    title = "relative variation of gyro-radius: $(round((r_max-r_min)/r_gyro, digits=6))",
    #    ) #subplot(2,2,3)
    # lines!(ax3, t_out,((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]) .^2 ) .^.5); #???
    # 
    # K_max = maximum((rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * m_e / 2 /q_e);
    # K_min = minimum((rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * m_e / 2 /q_e);
    # ax4 = Axis(f[2, 2],
    #    ylabel = "(K_{max} - K_{min})/K_0",
    #    xlabel = "time (s)",
    #    title = "relative variation of Kinetic energy: $(round((K_max-K_min)/1, digits = 16))",
    #    ) #subplot(2,2,4)
    # lines!(ax4, t_out,(rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * m_e / 2 /q_e)
    # 
    #   The current implementation adjusts the time-increment to 1/20
    #   of the gyro-period at the current particle position. That might
    #   lead to errors where the B-field varies abruptly over distances
    #   smaller than |1/r_gyro|. The mover conserves kinetic energy
    #   for particles in a uniform B-field to machine precision, and
    #   keeps relative variation of gyro-radius to ~4e-4.
    
    #  Copyright � Bjorn Gustavsson 20190118, bjorn.gustavsson@uit.no
    #  This is free software, licensed under GNU GPL version 2 or later

    #defining default parameters:

    dOPS = (nPerGyro = 20,
            event_fcn=[], 
            StopAfterEvent = 1,
            );

    """
    if OPS != [] #if nargin > 7
      dOPS = (; dOPS..., OPS...) #merge_structs(dOPS,OPS);
    end
    """

    nPerGyro = dOPS.nPerGyro;
    
    if isempty(dOPS.event_fcn)
      hasEventFcn = false;
      rv_e = [];
    else
      hasEventFcn = true;
      event_fcn = dOPS.event_fcn;
      iEvent = 1;
      r_prev = r0v0[1:3];
      v_prev = r0v0[4:6];
      StopAfterEvent = dOPS.StopAfterEvent;
      rv_e = [];
    end

    if isempty(wMax) #if nargin < 7 || isempty(wMax)
      wMax = 0;
    end

    ## Start assigning output variables:
    rv = zeros((6, length(t))) #rv[6,numel(t)] = 0;
    rv[:,1] = r0v0;
    
    # Initialize the particle position and velocity:
    r = rv[1:3,1];
    v = rv[4:6,1];
    # Starting time:
    t_running = t[1];
    i_next = 2;
    td_factor = 1 ./ nPerGyro;
    while t_running < t[end]

    # Electric field is 0 for my application, so 
      
      # Calculate the E and B-fields at current positions:
      if isempty(Ein) # "Special case for when the E-field depends on
                      # the local B-field (case: plasma-spheric
                      # corotation) - then the Bin function has to
                      # return both B and E fields
        B, E = Bin(t_running,r);
      else
        if isa(Ein, Function) #if isa(Ein,'function_handle')
          # Then we have a function for the E-field that might depend
          # on both time and position
          E = Ein(t_running,r);
        else
          # we have a constant E-field specified as a 3-by-1 array
          E = Ein;
        end
        if isa(Bin, Function) #if isa(Bin,'function_handle')
          # Then we have a function for the magnetic field that might
          # depend on both time and position.
          B = Bin(t_running,r);
        else
          B = Bin;
        end
      end

      ## Update the increment in time
      #  to ensure nice trajectories along the track use 1 20th (or
      #  what value we give the parameter: nPerGyro) of a gyro-period,
      #  or the time to the next requested time for output.
      #  
      #  Start with the gyro-frequency:
      w_c = abs(q*norm(B)/m);
      Dt = min(td_factor/(max(w_c,wMax)/2/pi), t[i_next]-t_running);
      
      ## Then the Boris-scheme:
      q_prime = Dt*q/(2*m);
      h = q_prime*B;
      s = 2*h/(1+norm(h)^2);
      u  = v + q_prime*E;
      u_prime = u + cross( u + cross( u, h ), s);
      
      v_halfstep = u_prime + q_prime*E;
      r = r + v_halfstep*Dt;
      v = v_halfstep;
      if hasEventFcn
        EventHappened = event_fcn(t,r,v,E,B,r_prev,v_prev);
        if EventHappened
          rv_e[iEvent].B = B;
          rv_e[iEvent].E = E;
          rv_e[iEvent].r = r;
          rv_e[iEvent].v = v;
          rv_e[iEvent].r_prev = r_prev;
          rv_e[iEvent].v_prev = v_prev;
          rv_e[iEvent].t = t_running;
          iEvent = iEvent + 1;
          if StopAfterEvent
            rv = rv[:,1:[i_next-1]];
            return [rv, rv_e]
          end
        end
        r_prev = r;
        v_prev = v;
      end
      t_running = t_running + Dt;
      if t_running == t[i_next]
        rv[:,i_next] = [r[:];v[:]];
        i_next = i_next+1;
      end
      
    end
    
    return [rv,rv_e]
end



# to do:
# test!

"""

struct DotStruct
  properties::Dict{Symbol, Any}
end
Dstruct() = DotStruct(Dict{Symbol, Any}())
Base.getproperty(x::DotStruct, property::Symbol) = getfield(x, :properties)[property]
Base.setproperty!(x::DotStruct, property::Symbol, value) = getfield(x, :properties)[property] = value
Base.propertynames(x::DotStruct) = keys(getfield(x, :properties))

##
n_mfp = 1e-2
E0 = 50 #EV
v_0    = (2*c.qe*E0/c.me).^(1/2); 
r0v0 = [0, 0, c.re+500e3, v_0, 0, 0]
Bin(p) = [0, 0, 4.5e-5]

rvt, rvt_e, t_end = ode_boris_mover_mfp(n_mfp, r0v0, -c.qe, c.me, Bin, sigma_tot, densityf)

w_e = (c.qe*norm(Bin([0, 0, 0]))/c.me);       # electron gyro-frequency
r_gyro = v_0/w_e;               # electron gyro-radius

t_out = rvt[7, :]
rv = rvt[1:6, :]
r_c = mean(rv[1:3,:], dims=2)
f = Figure()
ax1 = Axis(f[1, 1],
   ylabel = "y-position (m)",
   xlabel = "x-position (m)",
   title = "X-Y trajectory 100 gyrations",
   ) #subplot(2,2,1)
scatter!(ax1, rv[1,:], rv[2,:])

ax2 = Axis(f[1, 2],
   ylabel = "y-velocity (m/s)",
   xlabel = "x-velocity (m/s)",
   title = "v_x-v_y 100 gyrations",
   ) #subplot(2,2,3)
scatter!(ax2, rv[4,:], rv[5,:])

r_max = maximum(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
r_min = minimum(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
r_g =   mean(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
ax3 = Axis(f[2, 1],
   ylabel = "(r_max - r_min)/r_g",
   xlabel = "time (s)",
   title = "relative variation of gyro-radius: _dollar_(round((r_max-r_min)/r_gyro, digits=6))",
   ) #subplot(2,2,3)
lines!(ax3, t_out,((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]) .^2 ) .^.5); #???

K_max = maximum((rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * c.me / 2 /c.qe);
K_min = minimum((rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * c.me / 2 /c.qe);
ax4 = Axis(f[2, 2],
   ylabel = "(K_{max} - K_{min})/K_0",
   xlabel = "time (s)",
   title = "relative variation of Kinetic energy: _dollar_round((K_max-K_min)/1, digits = 16))",
   ) #subplot(2,2,4)
lines!(ax4, t_out,(rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * c.me / 2 /c.qe);
display(GLMakie.Screen(), f)

##


m_e = 9.1094e-31;        # electron mass (kg)
q_e = 1.6022e-19;        # electron charge (C)
B = 5e-5;                # Magnetic field strength (T)
w_e = (q_e*B/m_e);       # electron gyro-frequency
T_gyro = 1/(w_e/(2*pi)); # gyro-period
# Initial conditions and time-span
E_0 = 50 #EV
v_0    = (2*q_e*E_0/m_e).^(1/2); # velocity of 1 eV electron (m/s)
r_gyro = v_0/w_e;               # electron gyro-radius
t_out = LinRange(0,100e3*T_gyro,10001); # requested time-steps 

# ODE-integration:
rv, re = ode_boris_mover(t_out,[0;-r_gyro;0;v_0[1];0;0],-q_e,m_e,[0;0;0],[0;0;B]);

# Digestion of solution
using Statistics
r_c = mean(rv[1:3,:], dims=2); #center of 
using GLMakie


f = Figure()
ax1 = Axis(f[1, 1],
   ylabel = "y-position (m)",
   xlabel = "x-position (m)",
   title = "X-Y trajectory 100 gyrations",
   ) #subplot(2,2,1)
lines!(ax1, rv[1,:], rv[2,:])

ax2 = Axis(f[1, 2],
   ylabel = "y-velocity (m/s)",
   xlabel = "x-velocity (m/s)",
   title = "v_x-v_y 100 gyrations",
   ) #subplot(2,2,3)
lines!(ax2, rv[4,:], rv[5,:])

r_max = maximum(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
r_min = minimum(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
r_g =   mean(((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]).^2) .^.5);
ax3 = Axis(f[2, 1],
   ylabel = "(r_max - r_min)/r_g",
   xlabel = "time (s)",
   title = "relative variation of gyro-radius: _dollar_(round((r_max-r_min)/r_gyro, digits=6))",
   ) #subplot(2,2,3)
lines!(ax3, t_out,((rv[1,:] .- r_c[1]) .^2 + (rv[2,:] .- r_c[2]) .^2 ) .^.5); #???

K_max = maximum((rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * m_e / 2 /q_e);
K_min = minimum((rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * m_e / 2 /q_e);
ax4 = Axis(f[2, 2],
   ylabel = "(K_{max} - K_{min})/K_0",
   xlabel = "time (s)",
   title = "relative variation of Kinetic energy: _dollar_(round((K_max-K_min)/1, digits = 16))",
   ) #subplot(2,2,4)
lines!(ax4, t_out,(rv[4,:] .^2 + rv[5,:] .^2 + rv[6,:] .^2) * m_e / 2 /q_e)
display(GLMakie.Screen(), f)
"""