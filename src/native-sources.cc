// R builds package DLLs from top-level src files. Keep implementation files
// organized in subdirectories and compile them through this translation unit.

#include "distributions/DBTLKJCPC.cc"
#include "distributions/DBTInvGamma.cc"
#include "distributions/DBTJeffreys.cc"
#include "distributions/DBTMoment.cc"
#include "distributions/DBTInvMoment.cc"
#include "distributions/DBTSamplerMarker.cc"
#include "functions/BTLKJCholesky.cc"
#include "gamma/BTGammaCore.cc"
#include "invgamma/BTInvGammaCore.cc"
#include "lkj/BTLKJCore.cc"
#include "nonlocal/BTNonlocalCore.cc"
#include "samplers/BTSamplerDeclarations.cc"
#include "samplers/BTGatedSlice.cc"
#include "samplers/BTFactorSlice.cc"
#include "samplers/BTFiniteReadout.cc"
#include "samplers/BTImproperCheck.cc"
