!
! Program to generate MappingsCAR from OUTCAR
!
! Roberto Robles, 2019/08/07
!
      module mappingscar_gen
              
      contains        

      subroutine mappings_from_outcar(NameOUTCAR,enmaxw, onpl, oerror)
              
      implicit none        

      double precision :: enmaxw, enmax, efermi, cell_r(3,3), etotal
      double precision :: g1, g2, g3, gix, giy, giz
      double precision, allocatable :: kpt(:,:)

      integer :: i, j, ix, iy, iz, is, ik, oerror, isym
      integer :: nspin, nkpts, nbands, ngx, ngy, ngz, status
      integer, allocatable :: rangex(:), rangey(:), rangez(:) 
      integer, pointer :: onpl(:,:)

      character( len = 300) :: line, line2, name

      double precision :: tmpv(6)
      integer :: ip, ip2, ios2

      real, parameter :: tpi = 6.28318530717958647693d0
      real, parameter :: c = 0.26246582250210965422d0

      logical :: present, cell = .false., lfermi = .false.
      logical :: lngx = .false.

      character ( len = 99) :: NameOUTCAR

! extract parameters from OUTCAR

      write(*,'(A)') "Generating MappingsCAR from OUTCAR:"

      inquire(file=NameOUTCAR, exist=present)
      if(.NOT.present) then
       write(*,'(2A)') NameOUTCAR,' is not present'
       oerror = 1
       return
      endif

      open(29, file=NameOUTCAR)

      nkpts = 0
      nbands = 0
      ngx = 0
      ngy = 0
      ngz = 0

      do
       read(29,'(A)', iostat = status) line

       if ( status .lt. 0 ) exit

       if ( index(line,'gamma') .gt. 0 .and. index(line,'only') .gt. 0 ) then
        write(*,'(A)') "This program is not valid for the gamma version &
                        of VASP."
        write(*,'(A)') "Please rerun with the std version."
        oerror = 2
        return
       endif 

!     NKPTS / NBANDS : parse after the '=' sign (robust to VASP 5/6 layout)
       if ( index(line,'NKPTS') .gt. 0 .and. index(line,'NBANDS') .gt. 0 ) then
        ip = index(line,'NKPTS')
        ip2 = index(line(ip:),'=')
        if (ip2 .gt. 0) read(line(ip+ip2:),*,iostat=ios2) nkpts
        ip = index(line,'NBANDS')
        ip2 = index(line(ip:),'=')
        if (ip2 .gt. 0) read(line(ip+ip2:),*,iostat=ios2) nbands
        if (ios2 .eq. 0 .and. nkpts .gt. 0) then
         if (allocated(kpt)) deallocate(kpt)
         allocate(kpt(nkpts,3))
         write(*,'(A,I8)') " NBANDS =", nbands
         write(*,'(A,I8)') " NKPTS =", nkpts
        endif
       endif 

!     NGX, NGY, NGZ : parse after each '='
       if ( index(line,'NGX') .gt. 0 .and. index(line,'NGY') .gt. 0 .and. &
            index(line,'NGZ') .gt. 0 .and. .not.lngx ) then
        ip = index(line,'NGX')
        ip2 = index(line(ip:),'=')
        if (ip2 .gt. 0) read(line(ip+ip2:),*,iostat=ios2) ngx
        ip = index(line,'NGY')
        ip2 = index(line(ip:),'=')
        if (ip2 .gt. 0) read(line(ip+ip2:),*,iostat=ios2) ngy
        ip = index(line,'NGZ')
        ip2 = index(line(ip:),'=')
        if (ip2 .gt. 0) read(line(ip+ip2:),*,iostat=ios2) ngz
        if (ngx .gt. 0 .and. ngy .gt. 0 .and. ngz .gt. 0) then
         lngx = .true.
         allocate(rangex(ngx))
         allocate(rangey(ngy))
         allocate(rangez(ngz))
         write(*,'(A,3I6)') " NGX,Y,Z =", ngx, ngy, ngz
        endif
       endif 

       if ( index(line,'ENCUT') .gt. 0 .and. index(line,'=') .gt. 0 ) then
        ip = index(line,'ENCUT')
        ip2 = index(line(ip:),'=')
        read(line(ip+ip2:),*,iostat=ios2) enmax
        if (ios2 .eq. 0) then
         write(*,'(A,F7.1)') " ENCUT =", enmax
         if((enmax-enmaxw).gt.0.01) then
          write(*,'(A)') &
           "Cutoff from WAVECAR do not match cutoff from OUTCAR"
           oerror = 7
         elseif(enmax.ne.enmaxw) then
          write(*,'(A)') &
           "Cutoff from WAVECAR do not match cutoff from OUTCAR"
          write(*,'(A,F11.5)') &
           " We will use the value from WAVECAR = ", enmaxw
          enmax = enmaxw
         endif
        endif
       endif 

       if ( index(line,'ISPIN') .gt. 0 .and. index(line,'=') .gt. 0 ) then
        ip = index(line,'ISPIN')
        ip2 = index(line(ip:),'=')
        read(line(ip+ip2:),*,iostat=ios2) nspin
        if (ios2 .eq. 0) write(*,'(A,I2)') " NSPIN =", nspin
       endif 

       if ( index(line,'ISYM') .gt. 0 .and. index(line,'=') .gt. 0 ) then
        ip = index(line,'ISYM')
        ip2 = index(line(ip:),'=')
        read(line(ip+ip2:),*,iostat=ios2) isym
        if (ios2 .eq. 0 .and. isym .ne. 0) then
         write(*,'(A,I7)') &
           "ISYM must be equal to 0 and we found ISYM = ", isym
         write(*,'(A)') " Please run VASP again with ISYM = 0."
         oerror = 3
         return
        endif
       endif 

       if ( index(line,'reciprocal lattice vectors') .gt. 0 &
                .AND. .not.cell) then
        do i = 1,3
         read(29,'(A)',iostat=ios2) line2
         if (ios2 .ne. 0) exit
         read(line2,*,iostat=ios2) (tmpv(j),j=1,6)
         if (ios2 .eq. 0) then
          cell_r(i,1:3) = tmpv(4:6)
         else
          read(line2,*,iostat=ios2) (cell_r(i,j),j=1,3)
         endif
        enddo
        cell = .true.
        write(*,'(A)') " Reciprocal unit cell: "
        do i = 1,3
         write(*,'(3F13.9)') (cell_r(i,j),j=1,3)
        enddo 
       endif

       if ( index(line,'k-points in reciprocal') .gt. 0 &
                .and. allocated(kpt) ) then
        do ik = 1,nkpts
         read(29,'(A)',iostat=ios2) line2
         if (ios2 .ne. 0) exit
         read(line2,*,iostat=ios2) (tmpv(j),j=1,4)
         if (ios2 .ne. 0) read(line2,*,iostat=ios2) (tmpv(j),j=1,3)
         kpt(ik,1:3) = tmpv(1:3)
        enddo
        write(*,'(A)') " K-points in reciprocal lattice:"
        do ik = 1,nkpts
         write(*,'(1x,3F12.8)') kpt(ik,:)
        enddo
       endif

       if ( index(line,'E-fermi') .gt. 0 ) then
        ip = index(line,':')
        if (ip .gt. 0) then
         read(line(ip+1:),*,iostat=ios2) efermi
         if (ios2 .eq. 0) lfermi = .true.
        endif
       endif 

      enddo
      close(29)

      if(.not.cell) then
       write(*,'(A)') "Could not find the unit cell in OUTCAR."
       oerror = 4
       return
      endif 

      if(.not.lngx) then
       write(*,'(A)') "Could not find NGX, NGY, NGZ in OUTCAR."
       oerror = 5
       return
      endif 

      if(.not.lfermi) then
       write(*,'(A)') "E-fermi not found in OUTCAR. Please check."
       oerror = 6
       return
      endif 

      allocate(onpl(nspin, nkpts))
      onpl = 0

!      enmax = 400.0d0
!      efermi = -4.7847d0
!      nspin = 2
!      nkpts = 2
!      nbands = 47
!      ngx = 98 
!     ngy = 80 
!     ngz = 50

!     cell_r(1,1) = 0.050335570d0
!     cell_r(1,2) = -0.003355705d0
!     cell_r(1,3) = 0.0d0
!     cell_r(2,1) = -0.006711409d0
!     cell_r(2,2) = 0.067114094d0
!     cell_r(2,3) = 0.0d0
!     cell_r(3,1) = 0.0d0
!     cell_r(3,2) = 0.0d0
!     cell_r(3,3) = 0.100000000d0

      
!      kpt = 0
!       kpt(1,:) = [0.01250000,  0.01666667,  0.00000000]
!       kpt(2,:) = [-0.01250000,  0.01666667,  0.00000000]
!       kpt(1,:) = [ 0.25000000,  0.25000000,  0.00000000]
!       kpt(2,:) = [-0.25000000,  0.25000000,  0.00000000]

!      write(*,*) (kpt(1,j),j=1,3)
!      write(*,*) kpt(2,:)

! Generate MappingsCAR      

      call inilpc(ngx, ngy, ngz, rangex, rangey, rangez)

! We write the data to a file to keep compatibility with previous
! versions. The file will be deleted by default.

      open(21,file="MappingsCAR_gen",form="unformatted")

      write(21) efermi
      write(21) nspin, nkpts, ngx, ngy, ngz

      onpl = 0

      spins: do is = 1,nspin
      kpoints: do ik = 1,nkpts
       do iy = 1,ngy
        do ix = 1,ngx
          g1 = rangex(ix) + kpt(ik,1)
          g2 = rangey(iy) + kpt(ik,2)
          
          gix = ( g1*cell_r(1,1) + g2*cell_r(2,1) ) * tpi
          giy = ( g1*cell_r(1,2) + g2*cell_r(2,2) ) * tpi
         
          write(21) gix, giy
        enddo
       enddo 

       do iz = 1, ngz
        do iy = 1, ngy
         do ix = 1, ngx
          g1 = rangex(ix) + kpt(ik,1)
          g2 = rangey(iy) + kpt(ik,2)
          g3 = rangez(iz) + kpt(ik,3)
             
          gix = ( g1*cell_r(1,1) + g2*cell_r(2,1) + g3*cell_r(3,1) ) * tpi
          giy = ( g1*cell_r(1,2) + g2*cell_r(2,2) + g3*cell_r(3,2) ) * tpi
          giz = ( g1*cell_r(1,3) + g2*cell_r(2,3) + g3*cell_r(3,3) ) * tpi
          etotal = (gix**2 + giy**2 + giz**2)/c
          if(etotal.lt.enmax) then
           onpl(is, ik) = onpl(is, ik) + 1
!                  write(17,*) etotal
           write(21) ix,iy,iz
          endif
         enddo
        enddo
       enddo 

      enddo kpoints
      enddo spins

      close(21)
      return
      
      end subroutine mappings_from_outcar

!
! assign ranges
!
      subroutine inilpc (ngx,ngy,ngz,rangex,rangey,rangez)
      implicit none
      integer ngx, ngy, ngz
      integer rangeX(ngx),rangeY(ngy),rangez(ngz)
      integer ix, iy, iz

      do ix = 1,(ngx/2)+1
        rangex(ix) = ix-1
      enddo

      do ix = (ngx/2)+2,ngx
        rangex(ix) = ix-1-ngx
      enddo

      do iy = 1,(ngy/2)+1
        rangey(iy) = iy-1
      enddo

      do iy = (ngy/2)+2,ngy
        rangey(iy) = iy-1-ngy
      enddo

      do iz = 1,(ngz/2)+1
        rangez(iz) = iz-1
      enddo

      do iz = (ngz/2)+2,ngz
        rangez(iz) = iz-1-ngz
      enddo

      return

      end subroutine inilpc

      end module mappingscar_gen
