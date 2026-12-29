function Duffing_Rev10_reference(runGrid)
% Reference MATLAB implementation of the Rev10 Duffing state/tangent RK4
% procedure. C++/Python programs are the executed reproduction workflow.
% Run from supplement root. MATLAB port not executed in preparation.
% runGrid=true enables the 601-point and 2576-point scans (may be slow).
if nargin == 0, runGrid=false; end
Tf=2*pi/1.2; x0=[.99576;0];
P=readmatrix('Best_Metastable_Output_U3_U2_U5_U6_P4.xlsx');
P=P(all(isfinite(P),2),:); t=(P(:,1)-P(1,1))*1e9;
phase=-.197448; T0=125.8808; opt=odeset('RelTol',1e-10,'AbsTol',1e-12);
[~,q]=ode45(@(tau,z)[z(2);-.2*z(2)+z(1)-z(1)^3+.28*cos(1.2*tau+phase)],t/T0,x0,opt);
v=4+4*q(:,1); measured=P(:,3); e=measured-v;
fprintf('P4 linear Duffing RMSE %.6f V, R2 %.6f\n',sqrt(mean(e.^2)),1-sum(e.^2)/sum((measured-mean(measured)).^2));
figure; tiledlayout(2,1); nexttile;plot(t/1000,[measured,v,4+4*tanh(2*q(:,1))]);xlabel('Time (us)');ylabel('Voltage (V)');legend('CH2','Duffing linear','Duffing bounded');nexttile;plot(t/1000,e);xlabel('Time (us)');ylabel('Residual (V)');
periods=[500 1000 2000 5000 10000]; M=[];
for phi=[0,phase]
 for nstep=[128 256 512]
  [~,~,~,a]=calc(.2,.28,phi,nstep,500,10000,x0,Tf);
  M=[M;[repmat([phi nstep],numel(periods),1),periods(:),a(periods,:)] ]; %#ok<AGROW>
 end
end
disp(array2table(M,'VariableNames',{'phase','steps','periods','lambda1','lambda2'}))
if ~runGrid, return; end
g=.0:.001:.6; sample=zeros(numel(g),300); le=zeros(numel(g),1);
for i=1:numel(g)
 [le(i),~,sample(i,:),~]=calc(.2,g(i),0,128,500,300,x0,Tf);
end
figure;tiledlayout(2,1);nexttile;plot(g,sample,'.','MarkerSize',2);ylabel('Poincare x');xline(.28,'--');nexttile;plot(g,le);xline(.28,'--');yline(0);xlabel('gamma');ylabel('Largest exponent');
ds=.05:.01:.50; gs=.05:.01:.60; L=nan(numel(ds),numel(gs));
for i=1:numel(ds)
 for j=1:numel(gs)
  L(i,j)=calc(ds(i),gs(j),0,128,300,300,x0,Tf);
 end
end
figure;imagesc(gs,ds,L);axis xy;colorbar;hold on;plot(.28,.2,'kp','MarkerFaceColor','y');xlabel('gamma');ylabel('delta');title('Conditional Lyapunov exponent');
end
function [l1,l2,points,cum]=calc(d,g,phase,nstep,burn,keep,x0,Tf)
h=Tf/nstep; n=burn+keep; z=[x0;1;0;0;1]; pts=zeros(1,keep); cum=zeros(keep,2); total=[0 0];
c=cos((0:2*nstep)*pi/nstep+phase);
for j=1:n
 for k=1:nstep
  f1=rhs(z,d,g,c(2*k-1));f2=rhs(z+h*f1/2,d,g,c(2*k));f3=rhs(z+h*f2/2,d,g,c(2*k));f4=rhs(z+h*f3,d,g,c(2*k+1));
  z=z+h*(f1+2*f2+2*f3+f4)/6;
 end
 [Q,R]=qr(reshape(z(3:6),2,2),0); z(3:6)=Q(:);
 if j>burn
  ix=j-burn;total=total+log(abs(diag(R)))';cum(ix,:)=total/(ix*Tf);pts(ix)=z(1);
 end
end
l1=cum(end,1);l2=cum(end,2);points=pts;
end
function f=rhs(z,d,g,c)
x=z(1);y=z(2);J=[0 1;1-3*x*x -d]; tangent=J*reshape(z(3:6),2,2);
f=[y;-d*y+x-x^3+g*c;tangent(:)];
end
