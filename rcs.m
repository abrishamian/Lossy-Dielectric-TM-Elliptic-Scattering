       clear all
       close all
       clc
       close
       load s1.p
       load s2.p
       load s3.p
       plot(s1(:,1),s1(:,2),'b-.','Linewidth',2.5); hold;
       plot(s2(:,1),s2(:,2),'r*','Linewidth',2.5);
       plot(s3(:,1),s3(:,2),'k-.','Linewidth',2.);
       xlabel('\Phi Angle')
       ylabel(' \sigma/\lambda')
       title('Radar Cross Section of Lossy Dielectric Elliptic Cylinder,TM-Polarization')
       axis tight
       legend('Series','MoM','FDTD')
       gtext('\phi_0=-90^o;    f=1[GHz]')
       gtext('A=\lambda/2;    B=\lambda/4 ')
       gtext('\epsilon_{r}=5.;   \sigma= 0.1[S/m]')
      % print -depsc2 -r300 RCS.EPS
       print -djpeg -r200 RCS.jpg
       pause(5)
       close all
       clc


