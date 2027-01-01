- OpenFOAM 13 and 14 cases whose constant/chemistryProperties exists only as
  chemistryProperties.orig (SandiaD_LTS ships it so) run with their reactions,
  as OpenFOAM reads the .orig file; VelaCFD refused them ("chemistry needs
  mixture reactingMixture").
