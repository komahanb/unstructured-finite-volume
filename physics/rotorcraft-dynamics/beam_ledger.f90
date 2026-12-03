!=====================================================================!
! THE LEDGER OF A BEAM'S CUBIC TERMS: the strain energy generated from
! the placement of a rectangle's material box (elastic_hypothesis,
! Green's strain of the whole placement integrated over the section)
! against each energy written by hand, of the beam of stations given
! the rectangle's constants (elastic_beam of a beam_section) and of the
! rectangle (elastic_beam of a chord and a thickness). The third
! partials of each energy in the jet at rest are the coefficients of
! its cubic terms, and each pair printed as differing names a term the
! written energy omits or states otherwise. Both written energies turn
! their bending's axes by the twist, as their moments turn, so that
! they state the generated
!
!      (EI_l - EI_f) phi v_xx w_xx    (Hodges and Dowell 1974)
!
! and differ only by the terms of their ordering: the axial strain's of
! higher order (u_x^3, u_x v_xx^2, u_x w_xx^2, u_x phi_x^2), the
! warping's cubic couplings (u_x phi_xx^2, v_xx w_xx phi_xx), which
! neither states, and (GJ / 2) w_x v_xx phi_x of the strip's GJ. The
! ledger's reach: the strain energy alone, its cubic terms, and an
! untwisted rectangle, since the hypothesis states no pretwist, so
! that a coupling through the pretwist (the trapeze's p_x phi_x, the
! curvatures turned by the pretwist) is outside it; the warping beyond
! the strip's is of the second order and differs in the stiffness.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program beam_ledger

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold, interval, region
  use operation_field     , only : continuous_field, operator(+), operator(-), operator(*), operator(/)
  use operation_expression, only : expression, jet_form
  use operation_elasticity, only : elastic_body, elastic_beam, beam_section, BODY_BEAM
  use elastic_hypotheses  , only : elastic_hypothesis

  implicit none

  real(dp), parameter :: young = 70.0e9_dp, poisson = 0.3_dp, density = 2500.0_dp
  real(dp), parameter :: chord = 0.121_dp, thickness = 0.02_dp, blade_length = 1.56_dp
  character(len=7), parameter :: names(8) = ['u_x    ', 'v_x    ', 'w_x    ', 'v_xx   ', 'w_xx   ', 'phi    ', &
       &                                     'phi_x  ', 'phi_xx ']
  type(continuous_manifold) :: blade
  type(continuous_field)    :: bx, chord_field, thickness_field, zero, constants(2), energy_generated
  type(continuous_field), allocatable :: jets_generated(:)
  type(elastic_hypothesis)  :: generated
  type(elastic_body)        :: stations, rectangle
  type(beam_section)        :: section
  real(dp)                  :: shear, flap, lag

  blade = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('blade'))
  bx    = blade % coordinate('x')
  chord_field     = continuous_field(blade, [chord])
  thickness_field = continuous_field(blade, [thickness])
  zero            = continuous_field(blade, [0.0_dp])
  shear = young / (2.0_dp * (1.0_dp + poisson))
  flap  = young * chord * thickness**3 / 12.0_dp
  lag   = young * thickness * chord**3 / 12.0_dp

  ! the generated beam, the stations of the rectangle's constants, and
  ! the written rectangle
  generated = elastic_hypothesis(blade, 'gb', BODY_BEAM, interval(0.0_dp, blade_length), chord_field, &
       &                         thickness_field, density, young, poisson)
  constants = generated % twist_constants()
  section % axial    = continuous_field(blade, [young * chord * thickness])
  section % flap     = continuous_field(blade, [flap])
  section % lag      = continuous_field(blade, [lag])
  section % torsion  = shear * constants(1)
  section % trapeze  = continuous_field(blade, [flap + lag])
  section % mass     = continuous_field(blade, [density * chord * thickness])
  section % polar    = continuous_field(blade, [density * chord * thickness * (chord**2 + thickness**2) / 12.0_dp])
  section % flapwise = continuous_field(blade, [density * chord * thickness**3 / 12.0_dp])
  section % edgewise = continuous_field(blade, [density * thickness * chord**3 / 12.0_dp])
  section % offset   = zero
  section % angle    = zero
  section % pretwist = zero
  stations  = elastic_beam(blade, 'sb', bx, section)
  rectangle = elastic_beam(blade, 'rb', bx, density, young, poisson, chord, thickness_field)

  energy_generated = generated % strain_energy()
  jets_generated   = jets_of(generated % u, generated % v, generated % w, generated % phi)
  print '(a)', 'THE LEDGER OF THE CUBIC TERMS: the third partials of the strain energy in the jet at rest, &
       &generated from the placement against written'
  print '(a, es12.4, a, es12.4, a, es12.4)', '   EI_flap ', flap, ', EI_lag ', lag, ', EI_lag - EI_flap ', lag - flap
  call ledger('the stations of the rectangle''s constants', stations)
  call ledger('the rectangle', rectangle)

contains

  ! the jet's components the ledger differentiates in
  function jets_of(u, v, w, phi) result(jets)
    type(continuous_field), intent(in)  :: u, v, w, phi
    type(continuous_field), allocatable :: jets(:)
    jets = [u % derivative([bx]), v % derivative([bx]), w % derivative([bx]), v % derivative([bx, bx]), &
         &  w % derivative([bx, bx]), phi, phi % derivative([bx]), phi % derivative([bx, bx])]
  end function jets_of

  ! the cubic coefficients of the generated energy against a written
  ! one's, each pair that differs printed
  subroutine ledger(label, written)
    character(len=*)  , intent(in) :: label
    type(elastic_body), intent(in) :: written
    type(continuous_field), allocatable :: jets_written(:)
    type(continuous_field) :: first_generated, first_written, second_generated, second_written
    real(dp) :: cubic_generated, cubic_written, scale
    integer  :: a, b, c, differing

    jets_written = jets_of(written % u, written % v, written % w, written % phi)
    scale        = lag
    differing    = 0
    print '(2a)', '   against ', label
    do a = 1, size(names)
       first_generated = energy_generated % partial(jets_generated(a))
       first_written   = written % energy % partial(jets_written(a))
       do b = a, size(names)
          second_generated = first_generated % partial(jets_generated(b))
          second_written   = first_written % partial(jets_written(b))
          do c = b, size(names)
             cubic_generated = at_rest(second_generated % partial(jets_generated(c)))
             cubic_written   = at_rest(second_written % partial(jets_written(c)))
             if (abs(cubic_generated - cubic_written) > 1.0e-9_dp * scale) then
                differing = differing + 1
                print '(a, 3a8, a, es16.8, a, es16.8)', '      differs in ', names(a), names(b), names(c), &
                     & ' generated ', cubic_generated, ', written ', cubic_written
             else if (abs(cubic_generated) > 1.0e-9_dp * scale) then
                print '(a, 3a8, a, es16.8)', '      agrees in  ', names(a), names(b), names(c), ' both ', cubic_generated
             end if
          end do
       end do
    end do
    print '(a, i0, a)', '      ', differing, ' cubic coefficients differ'
  end subroutine ledger

  ! a field at rest: every component of the jet zero
  real(dp) function at_rest(f)
    type(continuous_field), intent(in) :: f
    type(expression)      :: g
    real(dp), allocatable :: q(:), gradient(:), position(:)
    integer               :: k
    g = jet_form(f % component(1))
    allocate(q(g % num_components()), source=0.0_dp)
    allocate(gradient(0:size(q) - 1))
    position = [(0.3_dp + 0.1_dp * real(k, dp), k = 1, max(3, g % num_position_coordinates()))]
    call g % gradient_at(q, [0.0_dp], at_rest, gradient, position)
  end function at_rest

end program beam_ledger
