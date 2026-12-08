# Utilities
export rotation_matrix, rotation_align_to_x
export hf, hq
export fibonacci_cylinder, fibonacci_ellipsoid
export is_inside_ellipsoid
export unit_tangent, unit_tangent_and_dt
export arclength, surface_area, ellipsoid_area, npoints_for_spacing

export gather!, gather_part!
export dense_solve!, assemble_swimming!

# Core types
export FluidBoundary, update_boundary!, move_boundary!
export Frame
export Discretisation, NearestDiscretisation, NystromDiscretisation
export nf, nq, total_quad_weight
export set_eps!, get_eps
export DEFAULT_HF, DEFAULT_EPS, DEFAULT_HQ_FACTOR
export supports_quadrature_weights, quadrature_weights!
export Model, FlagellumModel, CellBodyModel
export Part, MicroSwimmer, discretise
export grand_resistance_matrix, add_rigid_body_motion!
export multi_moments, ff2, ff3, ff4, farfield

# Cell body models
export EllipsoidBody, EllipsoidalGroovedBody, CylindricalGroovedBody, FlatGroovedBody

# Implicit body models
export ImplicitBodyModel, ImplicitEllipsoid, ImplicitGroovedEllipsoid
export implicit, bounding_radius

# Flagellum models
export PlanarFlagellum, QuasiPlanarFlagellum, ThreeDimensionalFlagellum
export PlanarStandingWaveFlagellum, ThreeDimensionalStandingWaveFlagellum
export ThreeDimensionalHarmonicFlagellum, StraightTailFlagellum, HelicalFlagellum

export Vane, PlanarVanedFlagellum, nearest_index, Nh

# Tube flagella
export TubeFlagellum, LineTubeFlagellum, SurfaceTubeFlagellum
export DEFAULT_Q_CS, DEFAULT_N_CS

# Kernels
export RegStokeslet, regularised_stokeslet!, regularised_blakelet!
export assemble!, assemble_swimming!, mul_swimming!

# Problems
export SwimmingProblem, ResistanceProblem, SwimmingTrajectoryProblem, ParticleTrajectoryProblem
export BackgroundFlow, NoFlow, LinearFlow, UniformFlow, ShearFlow
export SwimmingOperator, PreconditionerBox
export solve_problem!
export get_U, get_Ω, get_force_pts, get_forces
export translate_problem!, rotate_problem!

# Trajectories
export Trajectory, average_swimming_velocity, continue_periodic_trajectory!, continue_periodic_trajectory
export running_mean, centred_trajectory, translate_trajectory
export Helix, helix, fit_helix
export pitch, pitch_angle, curvature, torsion, chirality_sign
export axis_angular_velocity, axis_azimuthal_angle, axis_velocity, axis_polar_angle
export radius, axis_vector, initial_point, translate_helix, initial_helix_pars

# Quantification
export mean_std
export total_force, total_torque, total_power, total_force_and_torque
export stresslet_tensor, average_stresslet_tensor, disturbance_stresslet_tensor
export total_energy_dissipated
export VelocityFunction, FluidVelocity, AverageVelocityFunction
export VelocityField, PlanarVelocityField, get_velocity_function
export velocity_flux, velocity_flux_polar
export TimeAveragedPlanarVelocityField, TimeAveragedDisturbanceField
export shear_tensor, stresslet_from_shear, force_and_torque_shear
export singularity_strengths
export body_mobility_tensor, orientation_ode, axisym_shape_parameter, body_shape_parameter
# Repulsion relaxation
export raymarch_cloud!,relax_cloud!, surface_normal
