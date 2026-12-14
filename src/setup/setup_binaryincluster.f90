!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2021 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.bitbucket.io/                                          !
!--------------------------------------------------------------------------!
module setup
!
! This module sets up a rotating sphere with randomly-positioned sinks and
! a massive sink at the centre (single star or binary)
!
! :References: None
!
! :Owner: Cheryl Lau
!
! :Runtime parameters:
!   - BE_sphere        : *option to create a Bonnor-Ebert sphere*
!   - totmass_req      : *mass of sphere in solarm*
!   - pmass            : *particle mass resolution in solarm*
!   - r_sphere         : *radius of sphere in pc*
!   - mach             : *turbulence mach number*
!   - angvel_cgs       : *angular velocity in rad/s*
!   - cs_cgs           : *sound speed in sphere in cm/s*
!   - nptmass_clust    : *number of sinks in the cluster*
!   - binary_cen_sink  : *option to set the central sink as a binary*
!   - pin_cen_sink     : *option to stop the central sink from moving*
!   - make_sinks       : *option to create sinks dynamically*
!
! :Dependencies: 
!
 implicit none
 public  :: setpart

 private
 integer :: nptmass_clust
 integer :: iBEparam
 real    :: totmass_req,pmass,r_sphere
 real    :: mach,angvel_cgs,cs_cgs
 logical :: BE_sphere
 logical :: binary_cen_sink,pin_cen_sink,make_sinks
 logical :: isotherm,barotropic   ! if both false, adiabatic
 logical :: add_yso_heating

 integer :: iseed = -123456
 real    :: BErho_cen,BErad_phys,BErad_norm,BEmass,BEfac

contains

!----------------------------------------------------------------
!+
!  setup for a sphere with sinks 
!+
!----------------------------------------------------------------
subroutine setpart(id,npart,npartoftype,xyzh,massoftype,vxyzu,polyk,gamma,hfact,time,fileprefix)
 use physcon,      only:pi,solarm,pc,au,kboltz,mass_proton_cgs,gg,years 
 use dim,          only:maxvxyzu
 use units,        only:set_units,select_unit,utime,umass,udist,unit_density,unit_velocity,unit_ergg,unit_pressure
 use setup_params, only:rhozero,npart_total
 use io,           only:master,fatal,iverbose
 use spherical,    only:set_sphere
 use prompting,    only:prompt
 use eos,          only:ieos,gmw,equationofstate,temperature_coef,incl_yso_heating
 use part,         only:set_particle_type,igas,nptmass,xyzmh_ptmass,vxyz_ptmass,rhoh
 use timestep,     only:dtmax,tmax,nout,dtwallmax
 use centreofmass, only:reset_centreofmass
 use options,      only:nfulldump,nmaxdumps,icooling,iexternalforce,ishock_heating,ipdv_heating
 use kernel,       only:hfact_default
 use domain,       only:i_belong
 use ptmass,       only:icreate_sinks,rho_crit,rho_crit_cgs,r_crit,h_acc,h_soft_sinksink,h_soft_sinkgas
 use ptmass,       only:pin_sink,pin_all,isink_to_pin,r_merge_cond,r_merge_uncond
 use options,      only:iexternalforce
 use cooling,      only:Tfloor
 use velfield,     only:set_velfield_from_cubes
 use datafiles,    only:find_phantom_datafile
 use random,       only:ran2
 use kdtree,       only:tree_accuracy
 use rho_profile,  only:rho_bonnorebert
 integer,           intent(in)    :: id
 integer,           intent(inout) :: npart
 integer,           intent(out)   :: npartoftype(:)
 real,              intent(out)   :: xyzh(:,:)
 real,              intent(out)   :: vxyzu(:,:)
 real,              intent(out)   :: massoftype(:)
 real,              intent(out)   :: polyk,gamma,hfact
 real,              intent(inout) :: time
 character(len=20), intent(in)    :: fileprefix
 character(len=20), parameter     :: filevx = 'cube_v1.dat'
 character(len=20), parameter     :: filevy = 'cube_v2.dat'
 character(len=20), parameter     :: filevz = 'cube_v3.dat'
 integer :: ierr,npart_req,i,isink,io_file
 integer :: iBE,iBElast
 real    :: edge_density 
 real    :: cs,angvel,totmass,t_ff,psep,rmsmach,v2i,turbfac,turbboxsize,temp,u
 real    :: tempi,ponrhoi,xi,yi,zi,ri(3),r2i,vxi,vyi,vzi,vi(3),rhoi,eni,spsoundi
 real    :: sep,mbinary,angmom,h_acc0
 real    :: lowmass_innersink,lowmass_outersink,uppmass_innersink,uppmass_outersink
 real    :: r_thresh2,r2,mass,x,y,z
 real    :: ekin_tot,ekin_rot,ekin_oprot,ekin_tan,ekin_turb,ekin_netrot
 real    :: vradi(3),vradxi,vradyi,vradzi,vroti(3),vrotxi,vrotyi,vrotzi
 real    :: tan_vec(3),tan_uvec(3),tan2i,vtan
 real    :: rcol,r2col,colmass,colsigma,q_toomre
 real    :: central_density
 real, allocatable  :: rtab(:),rhotab(:)
 logical :: setexists,inexists
 character(len=120) :: filex,filey,filez
 character(len=100) :: filein,fileset,cwd


 !--Set units
 call set_units(dist=pc,mass=solarm,G=1.)

 !--Default values for the input params 
 BE_sphere        = .true. 
 totmass_req      = 200.0        ! total mass of gaseous sphere in Msun
 pmass            = 1d-4         ! particle mass in Msun
 r_sphere         = 0.5          ! radius of sphere in pc
 mach             = 12.          ! turbulence mach number
 angvel_cgs       = 4.0d-13      ! sphere rotation angular velocity in rad/s
 cs_cgs           = 1.86d4       ! sound speed in sphere in cm/s; 1.86e4 for 10 K, assuming mu = 2.381 & gamma = 1
 nptmass_clust    = 0            ! initial number of sinks in the cluster
 binary_cen_sink  = .false.      ! option to set the central sink as a binary
 pin_cen_sink     = .false.      ! option to stop the central sink from moving
 make_sinks       = .true.       ! option to create sinks dynamically
 isotherm         = .false. 
 barotropic       = .true. 
 add_yso_heating  = .true. 

 !--Check for existence of the .in and .setup files
 filein = trim(fileprefix)//'.in'
 inquire(file=filein,exist=inexists)
 fileset = trim(fileprefix)//'.setup'
 inquire(file=fileset,exist=setexists)

 !--Read values from .setup
 if (setexists) then
    call read_setupfile(fileset,ierr)
    if (ierr /= 0) then
       if (id == master) call write_setupfile(fileset)
       stop
    endif
    !--Prompt to get inputs and write to file
 elseif (id == master) then
    print "(a,/)",trim(fileset)//' not found: using interactive setup'
    call get_input_from_prompts()
    call write_setupfile(fileset)
 endif

 !--Check inputs 
 if (isotherm .and. barotropic) call fatal('setup_binaryincluster','pick either isotherm or barotropic')
 if (isotherm .and. add_yso_heating) call fatal('setup_binaryincluster','heating impossible with isotherm eos')
 if (.not.isotherm .and. .not.barotropic .and. maxvxyzu>3) then 
    stop 'If you want adiabatic eos, modify the Makefile to have ISOTHERMAL=no'
 endif 

 !--Convert to code units 
 cs      = cs_cgs/unit_velocity 
 angvel  = angvel_cgs*utime

 !-------------------------------------------------------------------------
 ! Placing the gas particles 
 !-------------------------------------------------------------------------

 !--Organise the particles into a spherical shape (Sets the initial xyzh)
 npart_req = nint(totmass_req/pmass)
 if (npart_req > size(xyzh(1,:))) call fatal('setup_binaryincluster','npart_req exceeded limit')
 if (BE_sphere) then
    iBE = 8192
    allocate(rtab(iBE),rhotab(iBE))
    call rho_bonnorebert(iBEparam,BErho_cen,edge_density,BErad_phys,BErad_norm,BEmass,BEfac,cs, &
                         iBE,iBElast,rtab,rhotab,ierr)
    central_density = BErho_cen
    r_sphere        = BErad_phys
    call set_sphere('closepacked',id,master,0.,r_sphere,psep,hfact_default,npart,xyzh, &
                    rhotab=rhotab(1:iBElast),rtab=rtab(1:iBElast),nptot=npart_total, &
                    exactN=.true.,np_requested=npart_req,mask=i_belong)
    deallocate(rtab,rhotab)
 else 
    call set_sphere('closepacked',id,master,0.,r_sphere,psep,hfact_default,npart,xyzh, &
                    nptot=npart_total, &
                    exactN=.true.,np_requested=npart_req,mask=i_belong)
 endif 

 !--Set particle properties
 npartoftype(:) = 0
 npartoftype(1) = npart
 massoftype(1)  = pmass 
 do i = 1,npart
    call set_particle_type(i,igas)
 enddo

 !--Recomptue cloud properties with new npart after calling set_sphere
 totmass    = npart*pmass
 rhozero    = totmass/(4./3.*pi*r_sphere**3)
 t_ff       = sqrt(3.*pi/(32.*rhozero)) 
 if (abs(totmass-totmass_req)/totmass_req > 0.1) call fatal('setup_binaryincluster','mass does not match requested value')

 !--Impose turbulent velocity field (Sets the initial vxyzu)
 vxyzu = 0.
 turbulent: if (mach > 0.) then
    call getcwd(cwd)

    filex  = find_phantom_datafile(filevx,'velfield_sphng_small')
    filey  = find_phantom_datafile(filevy,'velfield_sphng_small')
    filez  = find_phantom_datafile(filevz,'velfield_sphng_small')

    turbboxsize = r_sphere
    call set_velfield_from_cubes(xyzh(:,1:npart),vxyzu(:,:npart),npart, &
                                 filex,filey,filez,1.,turbboxsize,.false.,ierr)
    if (ierr /= 0) call fatal('setup','error setting up velocity field on clouds')

    rmsmach = 0.0
    do i = 1,npart
       v2i     = dot_product(vxyzu(1:3,i),vxyzu(1:3,i))
       rmsmach = rmsmach + v2i/cs**2
    enddo
    rmsmach = sqrt(rmsmach/npart)
    if (rmsmach > 0.) then
       turbfac = mach/rmsmach ! normalise the energy to the desired mach number
     else
       turbfac = 0.
    endif
    do i = 1,npart
       vxyzu(1:3,i) = turbfac*vxyzu(1:3,i)
    enddo
 endif turbulent

 !--Impose uniform rotation velocity (Further modifies the initial vxyzu)
 rotating: if (angvel > 0.) then 
    do i = 1,npart
       vxyzu(1,i) = vxyzu(1,i) - angvel*xyzh(2,i)
       vxyzu(2,i) = vxyzu(2,i) + angvel*xyzh(1,i)
    enddo
 endif rotating 

 !--Setting the centre of mass of the cloud to be zero
 call reset_centreofmass(npart,xyzh,vxyzu)

 !--Thermodynamic properties  
if (isotherm) then 
   ieos           = 1
elseif (barotropic) then 
   ieos           = 9 
else 
   ieos           = 2
   icooling       = 6
   ipdv_heating   = 1
   ishock_heating = 1
endif 

 if (ieos==1) then 
    gamma = 1.0
    polyk = cs*cs
 elseif (ieos==2) then
    gamma   = 1.4                                               ! specific heat capacity ratio
    Tfloor  = 3.                                                ! minimum gas temp
    temp    = 10.                                                  ! initial gas temp 
    vxyzu(4,1:npart) = kboltz * temp / (gmw*mass_proton_cgs*(gamma-1.)) /unit_ergg 
    polyk = vxyzu(4,1) * (gamma-1.0)
 elseif (ieos==9) then 
    gamma = 1.0
    polyk = 6.41e8/(unit_pressure/unit_density**1.0)  ! at rho=1e-18
    u = polyk/(gamma-1.0)
 endif 

 if (add_yso_heating) then 
    incl_yso_heating = .true. 
 else 
    incl_yso_heating = .false. 
 endif 


 !-------------------------------------------------------------------------
 ! Manually placing the stars (i.e. sink particles / point masses)
 !-------------------------------------------------------------------------

 !--Set sinks 
 nptmass = nptmass_clust 

 !--Place central massive sink 
 if (nptmass > 0) then 
    isink = 1
    xyzmh_ptmass(1:3,isink) = (/ 0.,0.,0. /)
    if (binary_cen_sink) then  ! As a binary star 
       sep      = 100*au/udist                     ! binary separation 
       mbinary  = 8. * 2.                          ! total mass of the binary 
       angmom   = 2.5d-1 * sqrt(mbinary**3 * sep)  ! L for equal mass pairs 
       xyzmh_ptmass(4,isink)  = mbinary ! mass 
       xyzmh_ptmass(5,isink)  = sep     ! h_acc    (est. accretion radius of the binary pair)
       xyzmh_ptmass(6,isink)  = sep     ! h_soft   (gravitational softening radius of the binary pair)
       xyzmh_ptmass(8,isink)  = 0.      ! spinx  
       xyzmh_ptmass(9,isink)  = 0.      ! spiny 
       xyzmh_ptmass(10,isink) = angmom  ! spinz    (internal angular momentum of the binary pair)
    else   ! As a single star
       h_acc0 = 5.d0*au/udist 
       xyzmh_ptmass(4,isink)  = 8. * 2. ! mass
       xyzmh_ptmass(5,isink)  = h_acc0  ! h_acc
       xyzmh_ptmass(6,isink)  = h_acc0  ! h_soft 
       xyzmh_ptmass(8,isink)  = 0.      ! spinx 
       xyzmh_ptmass(9,isink)  = 0.      ! spiny 
       xyzmh_ptmass(10,isink) = 0.      ! spinz 
   endif 
 endif 

 !--Place the rest of the sinks 
 if (nptmass > 1) then 
    uppmass_innersink   = 8.                 ! range of stellar masses in the cluster inner regions 
    lowmass_innersink   = 4. 
    uppmass_outersink   = 5.                 ! range of stellar masses in the cluster outer regions 
    lowmass_outersink   = 2. 
    r_thresh2           = (0.5*r_sphere)**2  ! where to divide the regions 

    do isink = 2,nptmass_clust
       call gen_random_pos(r_sphere,x,y,z)
       r2 = x**2 + y**2 + z**2 
       if (r2 < r_thresh2) then 
          call gen_random_mass(lowmass_innersink,uppmass_innersink,mass)
       else 
          call gen_random_mass(lowmass_outersink,uppmass_outersink,mass)
       endif 
       h_acc0 = 5.d0*au/udist
       xyzmh_ptmass(1,isink)  = x 
       xyzmh_ptmass(2,isink)  = y 
       xyzmh_ptmass(3,isink)  = z 
       xyzmh_ptmass(4,isink)  = mass 
       xyzmh_ptmass(5,isink)  = h_acc0
       xyzmh_ptmass(6,isink)  = h_acc0
       xyzmh_ptmass(8,isink)  = 0.      ! spinx 
       xyzmh_ptmass(9,isink)  = 0.      ! spiny 
       xyzmh_ptmass(10,isink) = 0.      ! spinz 
       vxyz_ptmass(1,isink)   = -1.d0*angvel*xyzmh_ptmass(2,isink)
       vxyz_ptmass(2,isink)   = angvel*xyzmh_ptmass(1,isink)
    enddo 
 endif 


 !-----------------------------------------------------
 ! Runtime settings 
 !-----------------------------------------------------

 !--Set options for input file, if .in file does not exist
 if (.not.inexists) then
    tmax      = 1.5*t_ff   ! Miyawaki+ 2026; beyond which dispersed by stellar rad
    dtmax     = 1.d-4*t_ff
    nout      = 100
    nfulldump = 1
    nmaxdumps = 1000
    dtwallmax = -1   ! s
    iverbose  = 1

    iexternalforce = 17  ! cluster potential (effectively off)
    tree_accuracy  = 0.5

    !-- Dynamically create new sinks during runtime (allow star formation)
    if (make_sinks) then 
       icreate_sinks    = 1
       rho_crit_cgs     = 1.d-10   !1e-12
       rho_crit         = rho_crit_cgs/unit_density
       h_acc            = 2.d0*hfact_default*(pmass/rho_crit)**(1.d0/3.d0)
       r_crit           = 2.0001d0*h_acc
       h_soft_sinkgas   = h_acc
       h_soft_sinksink  = h_acc
       r_merge_cond     = 2.0001d0*h_acc
       r_merge_uncond   = 2.0001d0*h_acc
    else 
       icreate_sinks    = 0
    endif 

    if (pin_cen_sink) then 
       pin_sink         = .true. 
       isink_to_pin     = 1
    endif 
 endif 


 !--Calculate ratio of turb to rotational energy 
 !  and estimate Toomre parameter 
 ekin_tot  = 0. 
 ekin_turb = 0. 
 ekin_tan  = 0. 
 ekin_rot  = 0. 
 ekin_oprot = 0. 
 rcol      = 0.7
 r2col     = rcol*rcol 
 colmass   = 0. 

 do i = 1,npart
    xi = xyzh(1,i)
    yi = xyzh(2,i)
    zi = xyzh(3,i)
    ri = (/ xi,yi,zi /)
    vxi = vxyzu(1,i)
    vyi = vxyzu(2,i)
    vzi = vxyzu(3,i)
    vi  = (/ vxi,vyi,vzi /)
    ekin_tot  = ekin_tot  + 5.d-1*pmass*dot_product(vi,vi)
    r2i = xi*xi + yi*yi + zi*zi
    if (r2i < r2col) colmass = colmass + pmass 

    tan_vec = (/ -yi, xi, 0.d0 /)
    tan2i   = yi*yi + xi*xi 
    tan_uvec = tan_vec / sqrt(tan2i) 
    vtan   = dot_product(vi,tan_uvec)
    vrotxi = (dot_product(vi,tan_vec)/tan2i)*tan_vec(1)
    vrotyi = (dot_product(vi,tan_vec)/tan2i)*tan_vec(2)
    vrotzi = (dot_product(vi,tan_vec)/tan2i)*tan_vec(3)
    vroti  = (/ vrotxi, vrotyi, vrotzi /)
    ekin_tan = ekin_tan + 5.d-1*pmass*dot_product(vroti,vroti)
    if (vtan > 0.) then 
       ekin_rot   = ekin_rot  + 5.d-1*pmass*dot_product(vroti,vroti)  ! in direction of rotation
    else 
       ekin_oprot = ekin_oprot  + 5.d-1*pmass*dot_product(vroti,vroti)  ! in opposite direction of rotation
    endif 

    vradxi = (dot_product(vi,ri)/r2i)*xi
    vradyi = (dot_product(vi,ri)/r2i)*yi
    vradzi = (dot_product(vi,ri)/r2i)*zi
    vradi  = (/ vradxi, vradyi, vradzi /)
    ekin_turb = ekin_turb + 5.d-1*pmass*dot_product(vradi,vradi)
 enddo 
 if (colmass < tiny(colmass)) stop 'increase rcol!'
 colsigma = colmass/(pi*r2col)
 q_toomre = cs*angvel/(pi*colsigma)
 ekin_netrot = ekin_rot - ekin_oprot

 open(2090,file='toomre_Q.dat',status='replace',iostat=io_file)
 write(2090,'(1a20)') 'Q'
 write(2090,'(1e20.10)') q_toomre
 close(2090)

 open(2080,file='ekin_rot.dat',status='replace',iostat=io_file)
 write(2080,'(4a20)') 'ekin_turb', 'ekin_tan (xy)', 'ekin_rot', 'ekin_netrot'
 write(2080,'(4e20.10)') ekin_turb, ekin_tan, ekin_rot, ekin_netrot
 close(2080)

end subroutine setpart



subroutine gen_random_pos(rmax,x,y,z)
 use random, only:ran2
 real, intent(in)  :: rmax 
 real, intent(out) :: x,y,z
 real :: r,rmin

 rmin = 0.2*rmax  ! not too close to origin

 r = rmax + 1  ! dummy 
 do while (r > rmax .or. r < rmin)
    x = 2.*(ran2(iseed)-0.5) *rmax 
    y = 2.*(ran2(iseed)-0.5) *rmax
    z = 2.*(ran2(iseed)-0.5) *rmax
    r = sqrt(x**2 + y**2 + z**2) 
 enddo 

end subroutine gen_random_pos 


subroutine gen_random_mass(lowbound,uppbound,mass)
 use random, only:ran2
 real, intent(in)  :: lowbound,uppbound 
 real, intent(out) :: mass 

 mass = lowbound + ran2(iseed)*(uppbound-lowbound)

end subroutine gen_random_mass 

!----------------------------------------------------------------
!
!  Prompt user for inputs
!
!----------------------------------------------------------------
subroutine get_input_from_prompts()
 use prompting,   only:prompt
 use physcon,     only:au,solarm
 use units,       only:umass,udist
 use rho_profile, only:prompt_BEparameters

 call prompt('Do you wish to set up a BE sphere',BE_sphere)
 call prompt_BEparameters(iBEparam,BErho_cen,BErad_phys,BErad_norm,BEmass,BEfac,umass,udist,au,solarm)
 call prompt('Enter the requested mass of the sphere (in Msun)',totmass_req)
 call prompt('Enter the particle mass (in Msun)',pmass)
 call prompt('Enter the radius of the sphere (in pc)',r_sphere)
 call prompt('Enter the turbulent mach number',mach)
 call prompt('Enter the angular velocity in rad s^-1',angvel_cgs)
 call prompt('Enter the sound speed in cm s^-1',cs_cgs)
 call prompt('Enter the number of stars in the cluster',nptmass_clust)
 call prompt('Is the central star a binary',binary_cen_sink)
 call prompt('Do you wish to pin the central star',pin_cen_sink)
 call prompt('Do you wish to dynamically create sinks during runtime',make_sinks)

 call prompt('Do you wish to use isothermal eos',isotherm)
 call prompt('Do you wish to use piecewise polytope eos',barotropic)
 call prompt('Do you wish to approx heating from YSOs',add_yso_heating)

end subroutine get_input_from_prompts

!----------------------------------------------------------------
!+
!  write parameters to setup file
!+
!----------------------------------------------------------------
subroutine write_setupfile(filename)
 use infile_utils, only: write_inopt
 character(len=*), intent(in) :: filename
 integer, parameter           :: iunit = 20
 integer                      :: i

 print "(a)",' writing setup options file '//trim(filename)
 open(unit=iunit,file=filename,status='replace',form='formatted')

 write(iunit,"(a)") '# input file for binary-in-cluster setup routines'
 call write_inopt(BE_sphere,'BE_sphere','set up BE sphere',iunit)
 call write_inopt(totmass_req,'totmass_req','requested total mass in sphere',iunit)
 call write_inopt(pmass,'pmass','particle mass',iunit)
 call write_inopt(r_sphere,'r_sphere','radius of sphere',iunit)
 call write_inopt(mach,'mach','turbulent mach number',iunit)
 call write_inopt(angvel_cgs,'angvel_cgs','angular velocity of sphere',iunit)
 call write_inopt(cs_cgs,'cs_cgs','sound speed in sphere',iunit)
 call write_inopt(nptmass_clust,'nptmass_clust','number of sinks in sphere',iunit)
 call write_inopt(binary_cen_sink,'binary_cen_sink','set the central star as a binary',iunit)
 call write_inopt(pin_cen_sink,'pin_cen_sink','pin the central star',iunit)
 call write_inopt(make_sinks,'make_sinks','dynamically create sink particles',iunit)
 call write_inopt(isotherm,'isotherm','use isothermal eos',iunit)
 call write_inopt(barotropic,'barotropic','use barotropic eos',iunit)
 call write_inopt(add_yso_heating,'add_yso_heating','include heating from YSOs',iunit)

 if (BE_sphere) then 
    call write_inopt(iBEparam,'iBE_options','The set of parameters to define the BE sphere',iunit)
    if (iBEparam==1 .or. iBEparam==2 .or. iBEparam==3) &
       call write_inopt(BErho_cen,'BErho_cen','central density of the BE sphere [code units]',iunit)
    if (iBEparam==1 .or. iBEparam==4 .or. iBEparam==6) &
       call write_inopt(BErad_phys,'BErad_phys','physical radius of the BE sphere [code units]',iunit)
    if (iBEparam==2 .or. iBEparam==4 .or. iBEparam==5) &
       call write_inopt(BErad_norm,'BErad_norm','normalised radius of the BE sphere',iunit)
    if (iBEparam==3 .or. iBEparam==5 .or. iBEparam==6) &
       call write_inopt(BEmass,'BEmass','mass radius of the BE sphere [code units]',iunit)
    if (iBEparam==4 .or. iBEparam==5)                  &
       call write_inopt(BEfac,'BEfac','over-density factor of the BE sphere [code units]',iunit)
 endif 

 close(iunit)

end subroutine write_setupfile

!----------------------------------------------------------------
!+
!  Read parameters from setup file
!+
!----------------------------------------------------------------
subroutine read_setupfile(filename,ierr)
 use infile_utils, only: open_db_from_file,inopts,read_inopt,close_db
 use io,           only: error
 use units,        only: select_unit
 character(len=*), intent(in)  :: filename
 integer,          intent(out) :: ierr
 integer, parameter            :: iunit = 21
 integer                       :: i,nerr,jerr,kerr
 type(inopts), allocatable     :: db(:)

 print "(a)",' reading setup options from '//trim(filename)
 call open_db_from_file(db,filename,iunit,ierr)

 call read_inopt(BE_sphere,'BE_sphere',db,ierr)
 call read_inopt(totmass_req,'totmass_req',db,ierr)
 call read_inopt(pmass,'pmass',db,ierr)
 call read_inopt(r_sphere,'r_sphere',db,ierr)
 call read_inopt(mach,'mach',db,ierr)
 call read_inopt(angvel_cgs,'angvel_cgs',db,ierr)
 call read_inopt(cs_cgs,'cs_cgs',db,ierr)
 call read_inopt(nptmass_clust,'nptmass_clust',db,ierr)
 call read_inopt(binary_cen_sink,'binary_cen_sink',db,ierr)
 call read_inopt(pin_cen_sink,'pin_cen_sink',db,ierr)
 call read_inopt(make_sinks,'make_sinks',db,ierr)
 call read_inopt(isotherm,'isotherm',db,ierr)
 call read_inopt(barotropic,'barotropic',db,ierr)
 call read_inopt(add_yso_heating,'add_yso_heating',db,ierr)

 if (BE_sphere) then 
    call read_inopt(iBEparam,'iBE_options',db,ierr)
    if (iBEparam==1 .or. iBEparam==2 .or. iBEparam==3) call read_inopt(BErho_cen,'BErho_cen',db,ierr)
    if (iBEparam==1 .or. iBEparam==4 .or. iBEparam==6) call read_inopt(BErad_phys,'BErad_phys',db,ierr)
    if (iBEparam==2 .or. iBEparam==4 .or. iBEparam==5) call read_inopt(BErad_norm,'BErad_norm',db,ierr)
    if (iBEparam==3 .or. iBEparam==5 .or. iBEparam==6) call read_inopt(BEmass,'BEmass',db,ierr)
    if (iBEparam==4 .or. iBEparam==5)                  call read_inopt(BEfac,'BEfac',db,ierr)
 endif 

 call close_db(db)

 if (ierr > 0) then
    print "(1x,a,i2,a)",'Setup_binaryincluster: ',nerr,' error(s) during read of setup file.  Re-writing.'
 endif

end subroutine read_setupfile

end module setup
