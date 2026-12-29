function results = Duffing_Rev17_P1_P2_P3()
% Reference port for Rev17 fixed-calibration Duffing comparisons.
% MATLAB R2019b+ (readmatrix, tiledlayout). Not executed in MATLAB during
% preparation. Executed reference workflow: rev11_p1_p2_p3/analysis/analyze.py.
% Uses a fixed 1-ns grid, not refitting on the scored records.
root = fileparts(fileparts(mfilename('fullpath')));
path = fullfile(root,'rev11_p1_p2_p3','upload');
files = dir(fullfile(path,'Best_Metastable_Output_U5_U6_U3_U2_P*.csv'));
[~,ind] = sort({files.name});
files = files(ind);
assert(numel(files)==3,'Expected three P1/P2/P3 captures.');
channels=[1 2 1]; phase=-0.197448; T0=125.8808; V0=4; A=4;
options=odeset('RelTol',1e-10,'AbsTol',1e-12);
out=zeros(3,7);
figure; tiledlayout(3,2);
for i=1:3
    P=readmatrix(fullfile(path,files(i).name),'NumHeaderLines',2);
    P=P(all(isfinite(P),2),:);
    assert(size(P,1)==1999 && size(P,2)==5,'Unexpected capture dimensions.');
    assert(all(abs(diff(P(:,1))-1e-9)<1e-15),'Unexpected sample spacing.');
    t=round((P(:,1)-P(1,1))*1e9);
    u=P(:,channels(i)+1);
    [~,state]=ode45(@(tau,z)[z(2);-.20*z(2)+z(1)-z(1)^3+.28*cos(1.2*tau+phase)],t/T0,[.99576;0],options);
    v=V0+A*state(:,1); vb=V0+A*tanh(2*state(:,1));
    band=(u>0.8 & u<7.2);
    e=u-v; eb=u-vb;
    out(i,:)=[i,channels(i),sqrt(mean(e.^2)),1-sum(e.^2)/sum((u-mean(u)).^2),sqrt(mean(e(band).^2)),sqrt(mean(eb.^2)),sqrt(mean(eb(band).^2))];
    nexttile;plot(t/1000,[u,v,vb]);title(sprintf('P%d CH%d',i,channels(i)));ylabel('Voltage (V)');xlabel('Elapsed time (us)');legend('Measured','Affine','Bounded','Location','best');
    nexttile;plot(t/1000,[e,eb]);ylabel('Residual (V)');xlabel('Elapsed time (us)');legend('Affine','Bounded','Location','best');
end
results=array2table(out,'VariableNames',{'Record','Channel','AffineRMSE_V','AffineR2','AffineBandRMSE_V','BoundedRMSE_V','BoundedBandRMSE_V'});
disp(results);
end
