% clear main variables
clear dt ett F FF Fp G s
%syms dt G s %R %d DELTA Gdx Gdy Gdz tt1 tt2 tt3 tt4 tt5 tt6 tt7 tt8 tt9 tt10 tt11 tt12 tt13 tt14 tt15 tt16 tt17 tt18 tt19 tt20
%sequence
mySeqDiagramFile=uigetfile(SEQFILESDIR,'Choose the Sequence diagram file');
%load symbolicWorking
load (mySeqDiagramFile)
NI=length(dt);
for i=1:NI
    set(SEQDT{i},'string',char(dt(i)))
    set(SEQGX{i},'string',char(G(i,1)))
    set(SEQGY{i},'string',char(G(i,2)))
    set(SEQGZ{i},'string',char(G(i,3)))
    set(SEQPI{i},'string',s(i))
end
for i=NI+1:NImax
    set(SEQDT{i},'string','')
    set(SEQGX{i},'string','')
    set(SEQGY{i},'string','')
    set(SEQGZ{i},'string','')
    set(SEQPI{i},'string','')
end
if isequal(size(b),[3 3])
    getsymsfromb
else
    disp('WARNING: loaded data do not contain b-matrix, you have to use GO buton first)')
end

% definition of the tt array, containing tt1,tt2, tt3,...,ttNI symbolic variables...
% NOTE that hete the indices run from 1 to NI instead of 0 to n as in the
% documentation. In all the formulas the indices were replaced accordingly.  
%tt1=0;
tt=sym('tt',[1 NI+1]);
syms tp tpp
% script own symbolic variables

