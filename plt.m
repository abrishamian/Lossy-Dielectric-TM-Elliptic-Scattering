close;
clear all
load cx.p
load cy.p
load mx.p
load my.p
load sx.p
load sy.p
plot(cx(:,1),cx(:,2),'linewidth',2.5);
hold;
plot(mx(:,1),mx(:,2),'r*');
plot(sx(:,1),sx(:,2),'k-.','linewidth',2.5);
legend('Series : x','MoM : x ','FDTD : x',2)
title('Distribution of electric filed along X axis, TM-Polarization')
xlabel('Distance [cm]')
ylabel('Electric Field [V/m]')
gtext('\phi_0=90^o;   f=1[GHz]')
gtext('A=\lambda/2;  B=\lambda/4 ')
gtext('\epsilon_{r}= 5. \sigma=0.1[S/m]')
pause(8)
print -djpeg -r150 ELX.jpg
% print -depsc2 -r100 ELXY.eps
 close all
 plot(cy(:,1),cy(:,2),'b-.','linewidth',2.5);
 hold;
 plot(my(:,1),my(:,2),'r*');
 plot(sy(:,1),sy(:,2),'k-.','linewidth',2.5);
legend('Series : y','MoM : y ','FDTD : y',3)
 title('Distribution of electric filed along Y axis, TM-Polarization')
 xlabel('Distance [cm]')
 ylabel('Electric Field [V/m]')
 axis tight
 gtext('\phi_0=90^o;   f=1[GHz]')
 gtext('A=\lambda/2;  B=\lambda/4 ')
 gtext('\epsilon_{r}= 5.   \sigma=0.1[S/m]')
 %print -depsc2 -r100 ELXY.eps
 print -djpeg -r150 ELY.jpg
 pause(8)
 close all