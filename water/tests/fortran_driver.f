      program drv
      implicit none
      include 'const.inc'
      include 'param.inc'
      include 'parfs.inc'
      include 'parfx.inc'
      include 'plot1.inc'
      include 'plot3.inc'
      include 'seq.inc'
      include 'site.inc'
      real pevap
      external pevap
      integer nc,nm,c,m,l,mm
      real t,tr,lf,lt,am,ad(9),aw(9)
      data ad/15.,15.,15.,15.,30.,30.,30.,30.,20./
      data aw/.8,.6,.4,.3,.2,.2,.2,.2,0./
      read(*,*) nc,nm
      do c=1,nc
        nlayer=9
        nlaypg=5
        cursys=FORSYS
        precro=8.
        fracro=.15
        fwloss(1)=.8
        fwloss(2)=.8
        fwloss(4)=.8
        tmelt(1)=0.
        tmelt(2)=.002
        stormf=.6
        basef=.3
        irract=0.
        snow=0.
        snlq=0.
        annet=0.
        read(*,*) sitlat
        do l=1,9
          adep(l)=ad(l)
          awtl(l)=aw(l)
          read(*,*) afiel(l),awilt(l)
          asmos(l)=afiel(l)*adep(l)
        enddo
        asmos(10)=0.
        do m=1,nm
          mm=mod(m-1,12)+1
          read(*,*) rain,t,tr,lf,lt
          tave=t
          maxtmp(mm)=t+tr/2
          mintmp(mm)=t-tr/2
          pet=pevap(mm)
          call h2olos(mm,lf,lt,0.0,1.0,am)
          write(*,'(8es14.5)') runoff,amov(9),amov(2),evap,tran,
     &      snow+snlq,asmos(1),asmos(4)
        enddo
      enddo
      end
