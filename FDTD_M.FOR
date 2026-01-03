      PROGRAM TM_FDTD
c         **********************************************************
c         *  SCATTERING OF ELECTROMAGNETIC WAVES FROM  CONDUCTING  *
c         *    CYLINDER BY FINITE DIFFERENCE TIME DOMAIN(FDTD)     *
c         *    INCIDEN WAVE  =  PLANE WAVE, TM MODE                *
c         *               <<<     FDTD   >>>                       *
c         **********************************************************
c
C*********************************************************************
      IMPLICIT NONE
	INTEGER MAX
	PARAMETER(MAX=500)

	INTEGER NSTEP,N_X,N_Y,NX,NY,NPML,NPX,NPY,I_C,J_C,I,J
	INTEGER NSF,I0,I1,J0,J1,M,N,K,NP,NC
	INTEGER NV(2,4*MAX),ISMAX,ISMIN,JSMIN,JSMAX
	INTEGER Imin,Imax,Jmin,Jmax

	REAL*8 PI,C,E0,U0,F0,ETA,LAMBDA0,DEL,DT,R0,R,T0,PWIDTH,DIST,
     &      Hy(MAX,MAX),Ezx(MAX,MAX),Ezy(MAX,MAX),SIG(15),SIGM(15),
	&      Ez(MAX,MAX),CaEzx(MAX,MAX),Hx(MAX,MAX),SIGX(15),
	&      CbEzx(MAX,MAX),CaEzy(MAX,MAX),CbEzy(MAX,MAX),Dahx(MAX,MAX),
     & 	  Dbhx(MAX,MAX),Dahy(MAX,MAX),Dbhy(MAX,MAX), Ca(MAX),Cb(MAX),
     &      Da(MAX),Db(MAX),SIDE,PHI,SIGY(15),SIGMAX,SIGMMAX,C1(15),
     &      C2(15),SIGMX(15),SIGMY(15),X(4*MAX),Y(4*MAX),BETA,ER,SIGD,
	&      A,B,A1,B1,AMP(MAX)

	COMPLEX*16 JC,ARG,EF_inc,Ezf_x(MAX),Ezf_y(MAX),JSZ(4*MAX),EZT,
	&           Ezs_low(MAX),Ezs_up(MAX),Ezs_right(MAX),Ezs_left(MAX),
	&           Hxs_low(MAX),Hxs_up(MAX),Hys_right(MAX),Hys_left(MAX),
     &           Js_low(MAX),Js_up(MAX),Js_right(MAX),Js_left(MAX),
	&           Ms_low(MAX),Ms_up(MAX),Ms_right(MAX),Ms_left(MAX),
	&           Ez_inc(MAX),Hx_inc(MAX),MSX(4*MAX),MSY(4*MAX),CX
	COMMON/CONSTANT/PI,BETA,LAMBDA0,ETA,U0,F0,JC
         
	NSTEP = 3000
      N_X = 300
      N_Y = 300
      NPML = 10             !  PML Cells

      I_C = N_X/2
      J_C = N_Y/2

      NX = N_X  +  1
      NY = N_Y + 1	   
      NPX = N_X - NPML
      NPY = N_Y - NPML

	PI = DACOS(-1.D0)			! PI = 3.1415
	JC = (0.D0,1.D0)            ! SQRT(-1)
      C = 2.99792458D8			! SPEED OF LIGHT
      E0 = 8.8541878D-12			! PERMITTIVITY OF FREE SPACE
      U0 = PI*4D-7				! PERMEABILITY OF FREE SPACE
      ETA = DSQRT(U0/E0)			! IMPEDANCE OF FREE SPACE
      F0 = 1.D9					! FREQUENCY
      LAMBDA0 = C/F0				! WAVELENGTH
	BETA = 2*PI/LAMBDA0
	ER = 5.
	SIGD = 0.1
C****************************************************************
C*                    Cylinder Data                             *
C****************************************************************
	A = LAMBDA0/2
	B = A/2
C****************************************************************
C*                     FDTD  METHOD PARAMETERS                  *
C****************************************************************
      DEL = LAMBDA0/(200.)           ! SPACE INCREMENT
      DT = DEL/C/2				  ! TIME INCREMENT
      NPML = 10                     !  NUMBER OF PML  
      R0 = DEXP(-16.D0)    		  !  REFLECTION COEFFICIENT
      M = 2      					  !  PML  PARAMETER
C***********************************************************************
C*                                   TF/SF							 *
C***********************************************************************     
      NSF = 4						   ! for scattering boundary
      I0 = NPML + 1 + NSF    
	I1 = N_X - NPML - NSF
      J0 = NPML + 1 + NSF    
	J1 = N_Y - NPML - NSF

      ISMAX = I1 + 2
      ISMIN = I0 - 2
      JSMAX = J1 + 2
      JSMIN = J0 - 2
C***********************************************************************
C*                          Pulse                                      *
C***********************************************************************
      PWIDTH = 15 			  ! PULSE WIDTH
      T0 = 60.D0				  ! CETER OF PULSE
C***********************************************************************
C*                           Field Initialization                      *
C***********************************************************************
      DO I = 1 , N_X
	 DO J = 1 , N_Y
        Hx(I,J) = 0.D0
        Hy(I,J) = 0.D0
	 ENDDO
	ENDDO

      DO I = 1 , NX
	 DO J = 1 , NY
        Ezx(I,J) = 0.D0
        Ezy(I,J) = 0.D0
        Ez(I,J) = 0.D0
	 ENDDO
	ENDDO
C***********************************************************************        
C*                     ... Frequency Domain Data  ...					 *
C***********************************************************************
      ARG = -JC*2*PI*F0*DT

	DO I = 1 , N_X
       Ezf_x(I) = 0.D0
	ENDDO
  
	DO J = 1 , N_Y
       Ezf_y(J) = 0.D0
	ENDDO

      DO I = 1 , MAX          
	 Ezs_low(I) = (0.D0,0.D0)
       Ezs_up(I) = (0.D0,0.D0)
       Hxs_low(I) = (0.D0,0.D0)
       Hxs_up(I) = (0.D0,0.D0)
       Js_low(I) = (0.D0,0.D0)
       Js_up(I) = (0.D0,0.D0)
       Ms_low(I) = (0.D0,0.D0)
       Ms_up(I) = (0.D0,0.D0)

       Ezs_left(I) = (0.D0,0.D0) 
       Ezs_right(I) = (0.D0,0.D0)
       Hys_left(I) = (0.D0,0.D0)
       Hys_right(I) = (0.D0,0.D0)
       Js_right(I) = (0.D0,0.D0) 
       Js_left(I) = (0.D0,0.D0)  
       Ms_left(I) = (0.D0,0.D0)
       Ms_right(I) = (0.D0,0.D0)        
	ENDDO
	DO I = 1 , 4*MAX
	 JSZ(I) = (0.D0,0.D0)
	 MSX(I) = (0.D0,0.D0)
	 MSY(I) = (0.D0,0.D0)
	ENDDO
C***********************************************************************
C               Coefficient Initialization                             *
C***********************************************************************
      DO I = 1, N_X
	 DO J = 1 , N_Y
        CaEzx(I,J) = 1.D0
        CbEzx(I,J) = DT/E0/DEL
        CaEzy(I,J) = 1.D0
        CbEzy(I,J) = DT/E0/DEL

        Dahx(I,J) = 1.D0
        Dbhx(I,J) = DT/U0/DEL
        Dahy(I,J) = 1.D0
        Dbhy(I,J) = DT/U0/DEL
	 ENDDO
	ENDDO
C*************************************************************
C*                   Cylinder Definition                     *
C************************************************************* 
      DO I = 1 , N_X
       DO J = 1 , N_Y
	  A1 = DEL*(I*1.D0-I_C)
	  B1 = DEL*(J*1.D0-J_C) 
        DIST = (A1/A)**2+(B1/B)**2
        IF(DIST.LE.1.D0)THEN
         CaEzx(I,J) = ((1.-(SIGD*DT/2/E0/Er))/(1.+(SIGD*DT/2/E0/Er)))
         CaEzy(I,J) = ((1.-(SIGD*DT/2/E0/Er))/(1.+(SIGD*DT/2/E0/Er)))
         CbEzx(I,J) = DT/(1.+(SIGD*DT/2/E0/Er))/DEL/E0/Er
         CbEzy(I,J) = DT/(1.+(SIGD*DT/2/E0/Er))/DEL/E0/Er      
        ENDIF
       ENDDO
      ENDDO             									
C*************************************************************
C*                   Buffer Fields                           *
C*************************************************************
      DO I = 1 , N_Y
       Ez_inc(I) = 0.D0
       Hx_inc(I) = 0.D0
	ENDDO
      EF_inc = (0.D0,0.D0)   ! incident wave in frequency domain

	DO  I = 1 , N_Y
       Ca(I) = 1.D0
       Cb(I) = DT/E0/DEL
       Da(I) = 1.D0
       Db(I) = DT/U0/DEL
	ENDDO

      SIGMAX = -DLOG(R0)*(M + 1.D0)/(2*ETA*NPML*DEL)
      SIGMMAX = SIGMAX*ETA**2
      
	DO I = 1 , NPML 
       SIGX(I) = SIGMAX*((I-0.5D0)/NPML)**M
       SIGY(I) = SIGMAX*((I-0.5D0)/NPML)**M
      ENDDO

      DO I = 1 , NPML    
       SIGMX(I) = SIGMMAX*(REAL(I)/NPML)**M
       SIGMY(I) = SIGMMAX*(REAL(I)/NPML)**M
      ENDDO
C*************************************************************
C                         Ezx PML                            *
C*************************************************************
      DO I = 1, NPML
       C1(I) = (1.D0 - SIGX(I)*DT/2/E0)/(1.D0 + SIGX(I)*DT/2/E0)
       C2(I) = DT/E0/DEL/(1.D0 + SIGX(I)*DT/2/E0)
      ENDDO  
      DO J = 2 , N_Y
       DO I = 2 , NPML + 1
        K = NPML + 2 - I
        CaEzx(I,J) = C1(K)
        CbEzx(I,J) = C2(K)	  	
       ENDDO
       DO I = NPX + 1 , N_X
        K = I - NPX
        CaEzx(I,J) = C1(K)
        CbEzx(I,J) = C2(K)     
       ENDDO
      ENDDO
C*************************************************************
C*                         Ezy                               *
C*************************************************************
      DO I = 1 , NPML
       C1(I) = (1.D0 - SIGY(I)*DT/2/E0)/(1.D0 + SIGY(I)*DT/2/E0)
       C2(I) = DT/E0/DEL/(1.D0 + SIGY(I)*DT/2/E0)    
      ENDDO
	  
      DO I = 2 , N_X
       DO J = 2 , NPML + 1
        K = NPML + 2 - J
        CaEzy(I,J) = C1(K)
        CbEzy(I,J) = C2(K)
       ENDDO               
       DO J = NPY + 1 , N_Y
        K = J - NPY
        CaEzy(I,J) = C1(K)
        CbEzy(I,J) = C2(K)
       ENDDO
      ENDDO
C************************************************************
C                        Hx                                 *
C************************************************************
      DO I = 1 , NPML
       C1(I) = (1.D0 - SIGMY(I)*DT/2/U0)/(1.D0 + SIGMY(I)*DT/2/U0)
       C2(I) = DT/U0/DEL/(1.D0 + SIGMY(I)*DT/2/U0)
	ENDDO
      DO  I = 2 , N_X
       DO J = 1 , NPML
        K = NPML + 1 - J
        Dahx(I,J) = C1(K)
        Dbhx(I,J) = C2(K)
       ENDDO
       DO J = NPY + 1 , N_Y
        K = J - NPY
        Dahx(I,J) = C1(K)
        Dbhx(I,J) = C2(K)		   
       ENDDO
      ENDDO
C************************************************************
C                        Hy                                *
C************************************************************
      DO I = 1 , NPML
       C1(I) = (1.D0 - SIGMX(I)*DT/2/U0)/(1.D0 + SIGMX(I)*DT/2/U0)
       C2(I) = DT/U0/DEL/(1.D0 + SIGMX(I)*DT/2/U0)   
	ENDDO

      DO J =  2 , N_Y
       DO I = 1 , NPML
        K = NPML + 1 - I
        Dahy(I,J) = C1(K)
        Dbhy(I,J) = C2(K)
       ENDDO
       DO I = NPX + 1 , N_X
        K = I - NPX
        Dahy(I,J) = C1(K)
        Dbhy(I,J) = C2(K)
       ENDDO
      ENDDO                      
C***********************************************************************
C*                           PML Buffers                               *
C***********************************************************************
      DO I = 1 , NPML
       SIG(I) = SIGMAX*((I-0.5D0)/NPML)**M
       SIGM(I) = SIGMMAX*(REAL(I)/NPML)**M   
      ENDDO

	DO I = 1 , NPML
       C1(I) = (1.D0 - SIG(I)*DT/2/E0)/(1.D0 + SIG(I)*DT/2/E0)
       C2(I) = DT/(1.D0 + SIG(I)*DT/2/E0)/E0/DEL
	ENDDO

      DO I = 2 , NPML + 1    !  Lower Side
       K = NPML + 2 - I
       Ca(I) = C1(K)
       Cb(I) = C2(K)
      ENDDO

      DO I = NPY + 1 , N_Y   !  Upper Side
       K = I - NPY
       Ca(I) = C1(K)
       Cb(I) = C2(K)
      ENDDO                     

C            Magnetic Field Coefficients
      DO I = 1 , NPML
       C1(I) = (1.D0 - SIGM(I)*DT/2/U0)/(1.D0 + SIGM(I)*DT/2/U0)
       C2(I) = DT/(1.D0 + SIGM(I)*DT/2/U0)/U0/DEL
	ENDDO

      DO I = 1 , NPML      !  Lower Side
       K = NPML + 1 - I
       Da(I) = C1(K)
       Db(I) = C2(K)
      ENDDO

      DO I = NPY + 1 , N_Y  ! Upper Side
       K = I - NPY
       Da(I) = C1(K)
       Db(I) = C2(K)
      ENDDO                   
C******************************************************************  
C*                        Main Time Loop                          *
C******************************************************************
      DO  N = 1 , NSTEP
       PRINT*,N
C*************************************************************
C*                       Electric Field Buffer               *
C*************************************************************
       DO I = 2 , N_Y      
        Ez_inc(I) = Ca(I)*Ez_inc(I) - Cb(I)*(Hx_inc(I)-Hx_inc(I-1))
    	 ENDDO         
C**************************************************************
C*                             Ezx                            *
C**************************************************************
       DO  I = 2 , N_X
	  DO J = 1 , N_Y 
         Ezx(I,J) = CaEzx(I,J)*Ezx(I,J) + CbEzx(I,J)*
	&              ( Hy(I,J) - Hy(I-1,J) )				
	  ENDDO
	 ENDDO       
C*****************************************************************        
C*                             Ezy                               *
C*****************************************************************
	 DO I = 1 , N_X
	  DO J = 2 , N_Y
        Ezy(I,J) = CaEzy(I,J)*Ezy(I,J)-CbEzy(I,J)*
	&            ( Hx(I,J) - Hx(I,J-1))
	  ENDDO
	 ENDDO    
C****************************************************************
C*                      Plane Wave Update                       *
C**************************************************************** 
       DO I = I0 , I1
        Ezy(I,J0) = Ezy(I,J0) + (DT/E0/DEL)*Hx_inc(J0-1)
        Ezy(I,J1) = Ezy(I,J1) - (DT/E0/DEL)*Hx_inc(J1)
       ENDDO

       DO I = 1 , N_X
	  DO J = 1 , N_Y  
	   Ez(I,J) = Ezx(I,J) + Ezy(I,J)
	  ENDDO
	 ENDDO      
C*******************************************************************
C*                           Excitation                            *
C*******************************************************************
       Ez_inc(J0-3) = DEXP(-0.5D0*((REAL(N)-T0)/PWIDTH)**2)  !ok
C*******************************************************************
C*                           Magnetic Field Buffer                 *
C*******************************************************************
       DO I = 2 , N_Y     
        Hx_inc(I-1) = Da(I-1)*Hx_inc(I-1) - Db(I-1)*
	&                   (Ez_inc(I)-Ez_inc(I-1))
	 ENDDO
C*******************************************************************
C*                               Hx                                *
C*******************************************************************
       DO I = 1 , N_X
	  DO J = 1 , N_X
         Hx(I,J) = Dahx(I,J)*Hx(I,J) - Dbhx(I,J)*
	&            (Ez(I,J+1)-Ez(I,J))
	  ENDDO
	 ENDDO
C*******************************************************************
C*                               Hy                                *
C*******************************************************************
       DO I = 1 , N_X
	  DO J = 1 , N_X       
         Hy(I,J) = Dahy(I,J)*Hy(I,J) + Dbhy(I,J)*
	&             (Ez(I+1,J) - Ez(I,J))
	  ENDDO
	 ENDDO
C*******************************************************************
C*                     Plane WAve Update                           *
C*******************************************************************
       DO I = I0 , I1             
        Hx(I,J0-1) = Hx(I,J0-1) + (DT/U0/DEL)*Ez_inc(J0)
        Hx(I,J1) = Hx(I,J1) - (DT/U0/DEL)*Ez_inc(J1)
       ENDDO
       DO J = J0 , J1
        Hy(I0-1,J) = Hy(I0-1,J) - (DT/U0/DEL)*Ez_inc(J)
        Hy(I1,J) = Hy(I1,J) + (DT/U0/DEL)*Ez_inc(J)
       ENDDO          	        
C*******************************************************************
C*                     Fourier Transformation   Ez                 *
C*******************************************************************
       CX = CDEXP(ARG*N)
       DO I = Ismin , Ismax       
        Ezs_low(I) = Ezs_low(I) + Ez(I,J0-2)*CX
       ENDDO

       DO I = Ismin , Ismax
        K = Ismax + Ismin - I           
        Ezs_up(I) = Ezs_up(I) + Ez(K,J1+2)*CX    
       ENDDO
 
       DO J = Jsmin , Jsmax
        K = Jsmax + Jsmin - J                    
        Ezs_left(J) = Ezs_left(J) + Ez(I0-2,K)*CX
       ENDDO
       
       DO J = Jsmin , Jsmax
        Ezs_right(J) = Ezs_right(J) + Ez(I1+2,J)*CX
       ENDDO       

       DO I = 1 , N_X
        Ezf_x(I) = Ezf_x(I) + Ez(I,J_C)*CX	   ! x-axis
       ENDDO

       DO J = 1 , N_Y
        Ezf_y(J) = Ezf_y(J) + Ez(I_C,J)*CX	   ! y-axis
       ENDDO	

       EF_inc = EF_inc + Ez_inc(J0)*CX 
C*****************************************************************
C*                      Fourier Transformation    Hxs & Hys      *       
C*****************************************************************
       DO I = ISMIN , ISMAX    
        Hxs_low(I)= Hxs_low(I) + Hx(I,J0-2)*CX
       ENDDO
       
       DO I = ISMIN , ISMAX
        K = ISMAX + ISMIN - I                     
        Hxs_up(I)= Hxs_up(I) + Hx(K,J1+2)*CX
       ENDDO
           
       DO J = JSMIN , JSMAX
        K = JSMAX + JSMIN - J            
        Hys_left(J)= Hys_left(J) + Hy(I0-2,K)*CX
       ENDDO
                
       DO J = JSMIN , JSMAX
        Hys_right(J)= Hys_right(J) + Hy(I1+2,J)*CX
       ENDDO
      ENDDO	      ! ... End of Main Loop..... 
C--------------<< NEAR SCATTERING FIELD AND EQUIVALENT CURRENT >>---------
C*****************************************************************
C                         Js  & Ms                               *
C*****************************************************************
      DO I = Ismin , Ismax
       Js_low(I) = Hxs_low(I)/EF_inc
       Js_up(I) = -Hxs_up(I)/EF_inc
       Ms_low(I) = Ezs_low(I)/EF_inc
       Ms_up(I) = -Ezs_up(I)/EF_inc
	ENDDO

	DO J = Jsmin , Jsmax
       Js_right(J) = Hys_right(J)/EF_inc    
       Js_left(J) = - Hys_left(J)/EF_inc               
       Ms_right(J) = Ezs_right(J)/EF_inc   
       Ms_left(J) = -Ezs_left(J)/EF_inc
	ENDDO

	N = Ismax-Ismin+1
	
	K = 1
	DO I = Ismin , Ismax	  	  
	 JSZ(K) = Js_low(I)	  
	 JSZ(K+N) = Js_right(I)
	 JSZ(K+2*N) = Js_up(I)
	 JSZ(K+3*N) = Js_left(I)
	 K = K + 1
	ENDDO

	K = 1
	DO I = Ismin , Ismax
	 MSX(K) = Ms_low(I)	  
	 MSX(K+N) = (0.D0,0.D0)
	 MSX(K+2*N) = Ms_up(I)
	 MSX(K+3*N) = (0.D0,0.D0)
	 K = K + 1
	ENDDO

	K = 1
	DO I = Ismin , Ismax
	 MSY(K) = (0.D0,0.D0)	  
	 MSY(K+N) = Ms_right(I)
	 MSY(K+2*N) = (0.D0,0.D0)
	 MSY(K+3*N) = Ms_left(I)
	 K = K + 1
	ENDDO
C*****************************************************************
C*                        Post Processing                        *
C*****************************************************************
	OPEN(1,FILE='sx.p')
	DO I = 1 , N_X
       AMP(I) = CDABS( Ezf_x(I)/EF_inc )
	ENDDO
      
	Imin = I0 - I_C
      Imax = I1 - I_C    
      DO I = -A/DEL , A/DEL
	 K = I0-IMIN+I
       WRITE(1,37) I*DEL*100 , AMP(K)
       WRITE(*,37) I*DEL*100 , AMP(K)
	ENDDO
	CLOSE(1)
C-------
	OPEN(2,FILE='sy.p')
	DO I = 1 , N_Y
       AMP(I) = CDABS(Ezf_y(I)/EF_inc)
	ENDDO 

	Jmin = J0 - J_C
      Jmax = J1 - J_C
	 
	DO J = -B/DEL , B/DEL
	 K =J0 - Imin+J
       WRITE(2,37) J*DEL*100 , AMP(K)
       WRITE(*,37) J*DEL*100 , AMP(K)
	ENDDO
	CLOSE(2)

 37    FORMAT(3X,F14.5,4X,F14.5)
C--------------------------<< FAR FIELD CALCULATION  >>-------------
      OPEN(3,FILE='s3.p')
c	N = (ISMAX-ISMIN) + 1
      SIDE = N*DEL     			   !  THE SIDE OF SQUARE	
      CALL SQUARE(SIDE,N,X,Y,NP,NC,NV)
	PRINT*,'  NUMBER OF POINTS=',NP
	PRINT*,'  NUMBER OF CELLS =',NC
	R = 10*LAMBDA0
	DO I = 0 , 360 , 10
	 PHI = REAL(I)*PI/180
	 CALL FARFIELD(R,PHI,NC,NV,X,Y,JSZ,MSX,MSY,EZT)
c	 WRITE(*,25) REAL(I-90) , CDABS(EZT)**2*2*PI*R/LAMBDA0
	 WRITE(3,25) REAL(I) , CDABS(EZT)**2*2*PI*R/LAMBDA0
	ENDDO
      CLOSE(3)
 25   FORMAT(3X,F15.6,3X,F15.6)
c-----------------------------------------------------------------------
	STOP
	END
C************************************************************************	  
      SUBROUTINE FARFIELD(R,PHI,NC,NV,X,Y,JSZ,MSX,MSY,EZ)
	IMPLICIT NONE
	INTEGER NC,NV(2,*)
	REAL*8 R,PHI,X(*),Y(*),PI,BETA,LAMBDA,ETA,U0,FR,W
	COMPLEX*16 PSI,FX,FY,EZ,JC,JSZ(*),MSX(*),MSY(*)
	COMMON/CONSTANT/PI,BETA,LAMBDA,ETA,U0,FR,JC
	W = 2*PI*FR
	CALL PSIZ(JSZ,X,Y,NC,NV,R,PHI,PSI)
	CALL FXYEQ(MSX,X,Y,NC,NV,R,PHI,FX)
	CALL FXYEQ(MSY,X,Y,NC,NV,R,PHI,FY)
	EZ	= -JC*W*U0*PSI + JC*BETA*(-FX*DSIN(PHI)+FY*DCOS(PHI))  
	RETURN
	END
C***********************************************************************	 
      SUBROUTINE PSIZ(JSZ,X,Y,NC,NV,R,PHI,PSI)
	IMPLICIT NONE
	INTEGER I,NC,NV(2,*)
	REAL*8 PI,BETA,LAMBDA,ETA,U0,FR,X(*),Y(*),R,PHI,DL,XC,YC
	COMPLEX*16 JC,PSI,KC,SUM,JSZ(*) 
	COMMON/CONSTANT/PI,BETA,LAMBDA,ETA,U0,FR,JC
      KC = CDEXP(-JC*(BETA*R+3*PI/4))/DSQRT(8*PI*BETA*R)
	SUM = (0.0,0.0)
	DO I = 1 , NC
	 DL = DSQRT(( X(NV(2,I)) - X(NV(1,I)) )**2 +
	&            ( Y(NV(2,I)) - Y(NV(1,I)) )**2 )
	 XC = ( X(NV(1,I)) + X(NV(2,I)) )/2
	 YC = ( Y(NV(1,I)) + Y(NV(2,I)) )/2
	 SUM = SUM + JSZ(I)*CDEXP(JC*BETA*(XC*DCOS(PHI)+YC*DSIN(PHI)))*DL
	ENDDO
	PSI = SUM*KC
	RETURN
	END
C***********************************************************************
      SUBROUTINE FXYEQ(MSXY,X,Y,NC,NV,R,PHI,RES)
	IMPLICIT NONE
	INTEGER I,NC,NV(2,*)
	REAL*8 PI,BETA,LAMBDA,ETA,U0,FR,X(*),Y(*),R,PHI,DL,XC,YC
	COMPLEX*16 JC,RES,KC,SUM,MSXY(*) 
	COMMON/CONSTANT/PI,BETA,LAMBDA,ETA,U0,FR,JC
      KC = CDEXP(-JC*(BETA*R+3*PI/4))/SQRT(8*PI*BETA*R)
	SUM = (0.0,0.0)
	DO I = 1 , NC
	 DL = DSQRT(( X(NV(2,I)) - X(NV(1,I)) )**2 +
	&            ( Y(NV(2,I)) - Y(NV(1,I)) )**2 )
	 XC = ( X(NV(1,I)) + X(NV(2,I)) )/2
	 YC = ( Y(NV(1,I)) + Y(NV(2,I)) )/2
	 SUM = SUM + MSXY(I)*CDEXP(JC*BETA*(XC*DCOS(PHI)+YC*DSIN(PHI)))*DL
	ENDDO
	RES = SUM*KC
	RETURN
	END
C***********************************************************************
	SUBROUTINE RTOP(X,Y,R,PHI)
	IMPLICIT NONE
	REAL*8 R,PHI,X,Y
	R = DSQRT(X*X + Y*Y )
	PHI = DATAN2(Y,X)
	RETURN
	END
C***********************************************************************
	SUBROUTINE TESTP(X,Y,A,B,ID,K,NP)
	IMPLICIT NONE
	REAL*8 X(*),Y(*),A,B,A1,B1,R
	INTEGER K,NP,ID
	DO K = 1 , NP
	 A1 = DABS(A - X(K))
	 B1 = DABS(B - Y(K))
	 R = DSQRT( A1*A1 + B1*B1  )
	 IF(R.LT.1.D-6)THEN
	  ID = 0
	  GOTO 100
	 ENDIF
	ENDDO
	ID = 1
	NP = NP + 1
	X(NP) = A
	Y(NP) = B
 100  CONTINUE
	RETURN
	END
C***********************************************************************
	SUBROUTINE SQUARE(SIDE,N,X,Y,NP,NC,NV)
	IMPLICIT NONE
	REAL*8 SIDE,X(*),Y(*),A,B,D
	INTEGER NP,NC,NV(2,*),ID,I,N,J,K
	D = SIDE/N
	NC = 0
	DO J = 1 , 4
	 DO I = 1 , N
	  IF(J.EQ.1)THEN
	   NC = NC + 1
	   A = -SIDE/2+(I-1)*D  
	   B = -SIDE/2 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(1,NC) = K
	   ELSE
	    NV(1,NC) = NP
	   ENDIF
	   A = -SIDE/2 + I*D  
	   B = -SIDE/2 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(2,NC) = K
	   ELSE
	    NV(2,NC) = NP
	   ENDIF
	  ELSEIF(J.EQ.2)THEN
	   NC = NC + 1
	   A = SIDE/2
	   B = -SIDE/2 + (I-1)*D 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(1,NC) = K
	   ELSE
	    NV(1,NC) = NP
	   ENDIF
	   A = SIDE/2   
	   B = -SIDE/2 + I*D 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(2,NC) = K
	   ELSE
	    NV(2,NC) = NP
	   ENDIF
	  ELSEIF(J.EQ.3)THEN
	   NC = NC + 1
	   A =-SIDE/2+N*D-(I-1)*D
	   B = SIDE/2 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(1,NC) = K
	   ELSE
	    NV(1,NC) = NP
	   ENDIF
	   A = -SIDE/2 + N*D - I*D   
	   B = SIDE/2 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(2,NC) = K
	   ELSE
	    NV(2,NC) = NP
	   ENDIF
	  ELSEIF(J.EQ.4)THEN
	   NC = NC + 1
	   A = -SIDE/2
	   B = -SIDE/2 + N*D-(I-1)*D 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(1,NC) = K
	   ELSE
	    NV(1,NC) = NP
	   ENDIF
	   A = -SIDE/2   
	   B = -SIDE/2 + N*D - I*D 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(2,NC) = K
	   ELSE
	    NV(2,NC) = NP
	   ENDIF
        ENDIF  
	 ENDDO
	ENDDO
	RETURN
	END
C***********************************************************************