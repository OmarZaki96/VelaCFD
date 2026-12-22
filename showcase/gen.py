import os,sys,math
def w(c,p,cls,body,obj=None):
    f=f'{c}/{p}'; os.makedirs(os.path.dirname(f),exist_ok=True)
    open(f,'w').write('FoamFile\n{ version 2.0; format ascii; class %s; object %s; }\n%s\n'%(cls,os.path.basename(p),body))
D=lambda c,p,b:w(c,p,'dictionary',b)
V='volVectorField';S='volScalarField'
def control(c,app,end,dt,wi,co=None,extra='',fmt='binary'):
    D(c,'system/controlDict',f'''application {app}; startFrom latestTime; startTime 0; stopAt endTime; endTime {end}; deltaT {dt};
writeControl {'adjustable' if co else 'runTime'}; writeInterval {wi}; purgeWrite 0; writeFormat {fmt}; writePrecision 8; writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no;
{f"adjustTimeStep yes; maxCo {co}; maxAlphaCo {co}; maxDeltaT 1;" if co else "adjustTimeStep no;"}
{extra}''')
def field(c,n,cls,dim,ini,bcs):
    w(c,'0/'+n,cls,f'dimensions {dim}; internalField uniform {ini};\nboundaryField\n{{\n'+'\n'.join(f'"{k}" {{ {v} }}' if '|' in k or '.*' in k else f'{k} {{ {v} }}' for k,v in bcs.items())+'\n}')
def block(c,verts,blocks,bnd,extra=''):
    D(c,'system/blockMeshDict','scale 1;\nvertices ('+' '.join('(%g %g %g)'%v for v in verts)+');\nblocks ('+'\n'.join(blocks)+');\nedges ();\nboundary (\n'+'\n'.join(f'{n} {{ type {t}; faces ({f}); }}' for n,t,f in bnd)+'\n);\nmergePatchPairs ();'+extra)
def box(x0,x1,y0,y1,z0,z1): return [(x0,y0,z0),(x1,y0,z0),(x1,y1,z0),(x0,y1,z0),(x0,y0,z1),(x1,y0,z1),(x1,y1,z1),(x0,y1,z1)]
XM,XP,YM,YP,ZM,ZP='(0 4 7 3)','(1 2 6 5)','(0 1 5 4)','(3 7 6 2)','(0 3 2 1)','(4 5 6 7)'
LAM='simulationType laminar;'
def dam(c='dam',h=.0125,end=1.6):
    n=lambda L:round(L/h)
    block(c,box(0,1.6,0,.5,0,.7),[f'hex (0 1 2 3 4 5 6 7) ({n(1.6)} {n(.5)} {n(.7)}) simpleGrading (1 1 1)'],[('atmosphere','patch',ZP),('walls','wall',XM+XP+YM+YP+ZM)])
    control(c,'interFoam',end,5e-4,.01,.6)
    D(c,'constant/transportProperties','phases (water air);\nwater { transportModel Newtonian; nu 1e-06; rho 1000; }\nair { transportModel Newtonian; nu 1.48e-05; rho 1; }\nsigma 0.07;')
    D(c,'constant/turbulenceProperties',LAM); w(c,'constant/g','uniformDimensionedVectorField','dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);')
    D(c,'system/fvSchemes','''ddtSchemes { default Euler; } gradSchemes { default Gauss linear; }
divSchemes { default none; div(rhoPhi,U) Gauss linearUpwind grad(U); div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }''')
    D(c,'system/fvSolution','''solvers {
"alpha.water.*" { nAlphaCorr 1; nAlphaSubCycles 2; cAlpha 1; MULESCorr no; nLimiterIter 5; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
"pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-5; relTol 0; }
p_rgh { solver GAMG; smoother DIC; tolerance 1e-6; relTol 0.05; } p_rghFinal { $p_rgh; relTol 0; tolerance 1e-6; }
"U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0; } }
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }''')
    D(c,'system/setFieldsDict','defaultFieldValues ( volScalarFieldValue alpha.water 0 );\nregions ( boxToCell { box (-1 -1 -1) (0.42 1 0.42); fieldValues ( volScalarFieldValue alpha.water 1 ); } );')
    D(c,'system/topoSetDict','actions ( { name c0; type cellSet; action new; source boxToCell; box (-1 -1 -1) (9 9 9); } { name c0; type cellSet; action subtract; source boxToCell; box (0.95 0.175 -1) (1.05 0.325 0.2); } );')
    field(c,'U',V,'[0 1 -1 0 0 0 0]','(0 0 0)',{'atmosphere':'type pressureInletOutletVelocity; value uniform (0 0 0);','walls':'type noSlip;'})
    field(c,'alpha.water',S,'[0 0 0 0 0 0 0]','0',{'atmosphere':'type inletOutlet; inletValue uniform 0; value uniform 0;','walls':'type zeroGradient;'})
    field(c,'p_rgh',S,'[1 -1 -2 0 0 0 0]','0',{'atmosphere':'type totalPressure; p0 uniform 0;','walls':'type fixedFluxPressure; value uniform 0;'})
def step(c='step',n=200,end=4):
    # x: 0 .6 3 ; y: 0 .2 1 ; one cell in z
    X=[0,.6,3];Y=[0,.2,1]; vs=[(x,y,z) for z in (0,.1) for y in Y for x in X]
    v=lambda i,j,k:i+3*j+9*k
    def hx(i,j): return f'hex ({v(i,j,0)} {v(i+1,j,0)} {v(i+1,j+1,0)} {v(i,j+1,0)} {v(i,j,1)} {v(i+1,j,1)} {v(i+1,j+1,1)} {v(i,j+1,1)}) ({round((X[i+1]-X[i])*n)} {round((Y[j+1]-Y[j])*n)} 1) simpleGrading (1 1 1)'
    q=lambda a,b:f'({v(*a,0)} {v(*b,0)} {v(*b,1)} {v(*a,1)})'
    zf=lambda i,j,k:f'({v(i,j,k)} {v(i+1,j,k)} {v(i+1,j+1,k)} {v(i,j+1,k)})'
    B=[(0,0),(0,1),(1,1)]
    block(c,vs,[hx(*b) for b in B],[('inlet','patch',q((0,0),(0,1))+q((0,1),(0,2))),('outlet','patch',q((2,1),(2,2))),('walls','patch',q((0,0),(1,0))+q((0,2),(1,2))+q((1,2),(2,2))+q((1,0),(1,1))+q((1,1),(2,1))),('sides','empty',' '.join(zf(*b,k) for b in B for k in (0,1)))])
    control(c,'rhoCentralFoam',end,1e-4,.02,.3)
    D(c,'constant/turbulenceProperties',LAM)
    D(c,'constant/thermophysicalProperties','thermoType { type hePsiThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }\nmixture { specie { molWeight 11640.3; } thermodynamics { Cp 2.5; Hf 0; } transport { mu 0; Pr 1; } }')
    D(c,'system/fvSchemes','fluxScheme Kurganov; ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; div(tauMC) Gauss linear; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; reconstruct(rho) vanLeer; reconstruct(U) vanLeerV; reconstruct(T) vanLeer; } snGradSchemes { default corrected; }')
    D(c,'system/fvSolution','solvers { "(rho|rhoU|rhoE)" { solver diagonal; } "(U|h|e)" { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-9; relTol 0.01; } }')
    e={'sides':'type empty;'}
    field(c,'U',V,'[0 1 -1 0 0 0 0]','(3 0 0)',{'inlet':'type fixedValue; value uniform (3 0 0);','outlet':'type zeroGradient;','walls':'type slip;',**e})
    for n_,d in (('T','[0 0 0 1 0 0 0]'),('p','[1 -1 -2 0 0 0 0]')): field(c,n_,S,d,'1',{'inlet':'type fixedValue; value uniform 1;','outlet':'type zeroGradient;','walls':'type zeroGradient;',**e})
def plume(c='plume',n=192,end=32):
    block(c,box(0,4,0,1,0,.1),[f'hex (0 1 2 3 4 5 6 7) ({4*n} {n} 1) simpleGrading (1 ((0.5 0.5 4) (0.5 0.5 0.25)) 1)'],[('floor','wall',YM),('ceiling','wall',YP),('left','cyclic',XM.replace('(0 4 7 3)','(0 4 7 3)')+'; neighbourPatch right; dummy (0') if 0 else ('ends','wall',XM+XP),('sides','empty',ZM+ZP)])
    control(c,'buoyantBoussinesqPimpleFoam',end,.008,.08)
    D(c,'constant/transportProperties','transportModel Newtonian; nu 1e-4; beta 1; TRef 0; Pr 1; Prt 1;'); D(c,'constant/turbulenceProperties',LAM)
    w(c,'constant/g','uniformDimensionedVectorField','dimensions [0 1 -2 0 0 0 0]; value (0 -1 0);')
    D(c,'system/fvSchemes','ddtSchemes { default backward; } gradSchemes { default Gauss linear; } divSchemes { default none; div(phi,U) Gauss linear; div(phi,T) Gauss limitedLinear 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }')
    D(c,'system/fvSolution','solvers { p_rgh { solver GAMG; smoother DIC; tolerance 1e-6; relTol 0.02; } p_rghFinal { $p_rgh; relTol 0; } "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-7; relTol 0; } }\nPIMPLE { momentumPredictor yes; nNonOrthogonalCorrectors 0; nCorrectors 2; pRefCell 0; pRefValue 0; }')
    e={'sides':'type empty;'}
    field(c,'U',V,'[0 1 -1 0 0 0 0]','(0 0 0)',{'.*':'type noSlip;',**e})
    field(c,'p_rgh',S,'[0 2 -2 0 0 0 0]','0',{'.*':'type fixedFluxPressure; rho rhok; value uniform 0;',**e})
    field(c,'T',S,'[0 0 0 1 0 0 0]','0',{'floor':'type fixedValue; value uniform 0.5;','ceiling':'type fixedValue; value uniform -0.5;','ends':'type zeroGradient;',**e})
    field(c,'alphat',S,'[0 2 -1 0 0 0 0]','0',{'.*':'type calculated; value uniform 0;',**e})
    # small random temperature so that convection starts everywhere
    import random; random.seed(3)
    t=open(c+'/0/T').read().replace('uniform 0;\nboundary','nonuniform List<scalar> %d (%s);\nboundary'%(4*n*n,' '.join('%.4f'%random.uniform(-.05,.05) for _ in range(4*n*n))),1); open(c+'/0/T','w').write(t)
def ext(c,U,dom,base,snap,nu,end,dt,wi,bnds,wallU):
    x0,x1,y0,y1,z0,z1=dom; n=lambda L:round(L/base)
    block(c,box(*dom),[f'hex (0 1 2 3 4 5 6 7) ({n(x1-x0)} {n(y1-y0)} {n(z1-z0)}) simpleGrading (1 1 1)'],bnds)
    D(c,'system/snappyHexMeshDict',snap)
    control(c,'pisoFoam' if 0 else 'pimpleFoam',end,dt,wi,extra='functions { Q { type Q; libs (fieldFunctionObjects); writeControl writeTime; } fc { type forceCoeffs; libs (forces); writeControl timeStep; writeInterval 5; patches (%s); rho rhoInf; rhoInf 1; magUInf 1; lRef 1; Aref 1; liftDir (0 0 1); dragDir (1 0 0); CofR (0.5 0 0); pitchAxis (0 1 0); } }'%' '.join(wallU))
    D(c,'constant/transportProperties',f'transportModel Newtonian; nu {nu};')
    D(c,'constant/turbulenceProperties','simulationType LES; LES { LESModel WALE; turbulence on; printCoeffs on; delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } }')
    D(c,'system/fvSchemes','''ddtSchemes { default backward; } gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes { default none; div(phi,U) Gauss LUST grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear limited 0.5; } interpolationSchemes { default linear; } snGradSchemes { default limited 0.5; }''')
    D(c,'system/fvSolution','''solvers { p { solver GAMG; smoother GaussSeidel; tolerance 1e-6; relTol 0.05; } pFinal { $p; relTol 0.02; } "Phi" { $p; }
"U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-7; relTol 0.05; maxIter 30; } }
potentialFlow { nNonOrthogonalCorrectors 5; }
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }''')
    far=[b[0] for b in bnds if b[0] not in ('inlet','outlet','ground')]
    u=f'({U} 0 0)'
    b={'inlet':f'type fixedValue; value uniform {u};','outlet':f'type inletOutlet; inletValue uniform (0 0 0); value uniform {u};',**{k:'type slip;' for k in far},**wallU}
    if any(q[0]=='ground' for q in bnds): b['ground']=f'type fixedValue; value uniform {u};'
    field(c,'U',V,'[0 1 -1 0 0 0 0]',u,b)
    field(c,'p',S,'[0 2 -2 0 0 0 0]','0',{**{k:'type zeroGradient;' for k in b},'outlet':'type fixedValue; value uniform 0;',**{k:'type slip;' for k in far}})
    field(c,'nut',S,'[0 2 -1 0 0 0 0]','0',{**{k:'type calculated; value uniform 0;' for k in b},**{k:'type nutUSpaldingWallFunction; value uniform 0;' for k in wallU}})
def snappy(geo,surf,regions,loc,feat=60):
    return f'''castellatedMesh true; snap true; addLayers false;
geometry {{ {geo} }}
castellatedMeshControls {{ maxLocalCells 20000000; maxGlobalCells 30000000; minRefinementCells 10; maxLoadUnbalance 0.1; nCellsBetweenLevels 4; features ();
refinementSurfaces {{ {surf} }} resolveFeatureAngle {feat}; refinementRegions {{ {regions} }} locationInMesh {loc}; allowFreeStandingZoneFaces false; }}
snapControls {{ nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5; }}
addLayersControls {{ relativeSizes true; layers {{ }} expansionRatio 1; finalLayerThickness 0.3; minThickness 0.1; nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 2; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50; }}
meshQualityControls {{ maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minFlatness 0.5; minVol 1e-15; minTetQuality 1e-30; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.02; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }}
mergeTolerance 1e-6;'''
def jet(c='jet',base=.08,end=3,dt=.0025,wi=.0125):
    s=snappy('jet.stl { type triSurfaceMesh; name jet; } near { type searchableBox; min (-0.1 -0.42 -0.28); max (1.5 0.42 0.42); } mid { type searchableBox; min (-0.3 -0.6 -0.5); max (2.4 0.6 0.8); }','jet { level (4 4); }','near { mode inside; levels ((1e15 3)); } mid { mode inside; levels ((1e15 2)); }','(-1.013 0.517 0.713)')
    ext(c,1,(-1.6,4,-1.6,1.6,-1.6,1.6),base,s,2e-6,end,dt,wi,[('inlet','patch',XM),('outlet','patch',XP),('far','patch',YM+YP+ZM+ZP)],{'jet':'type noSlip;'})
def car(c='car',base=.08,end=3,dt=.0025,wi=.0125):
    wh=' '.join(f'wheel{j}.stl {{ type triSurfaceMesh; name wheel{j}; }}' for j in range(4))
    s=snappy('carbody.stl { type triSurfaceMesh; name body; } '+wh+' near { type searchableBox; min (-0.08 -0.24 -1); max (1.5 0.24 0.30); } mid { type searchableBox; min (-0.3 -0.45 -1); max (2.6 0.45 0.5); }','body { level (4 5); } "wheel.*" { level (4 4); }','near { mode inside; levels ((1e15 3)); } mid { mode inside; levels ((1e15 2)); }','(-1.013 0.517 0.713)')
    W={'body':'type noSlip;'}
    for j,(x,r) in enumerate(((.205,.066),(.205,.066),(.835,.066),(.835,.066))): W[f'wheel{j}']=f'type rotatingWallVelocity; origin ({x} 0 {r+.001}); axis (0 1 0); omega {1/r:.4f}; value uniform (0 0 0);'
    ext(c,1,(-1.6,4,-1.6,1.6,.006,1.606),base,s,2e-6,end,dt,wi,[('inlet','patch',XM),('outlet','patch',XP),('ground','wall',ZM),('far','patch',YM+YP+ZP)],W)
GPU={'jet':lambda:jet(end=2.6,dt=.0025,wi=.01),'car':lambda:car(end=2.6,dt=.0025,wi=.01),'dam':lambda:dam(h=.01,end=1.6),'step':lambda:step(n=300,end=4),'plume':lambda:plume(n=256,end=30)}
if __name__=='__main__':
    for n in sys.argv[1:]: globals()[n]()
