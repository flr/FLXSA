#include "flrxsa.h"

// Errors are passed back in 'err': calling Rf_error() here would skip the
// destructors of the C++ objects
static SEXP runXSA(SEXP Stock, SEXP CPUE, SEXP Control, SEXP diags,
   const char **err)
   {
   int MinAge = 0, MaxAge = 0, Plusgroup = 0, MinYear = 0, MaxYear = 0;

  // Validate before any C++ object exists: Rf_error() skips destructors
  if (!InputRange(GET_SLOT(Stock, Rf_install("range")),
    &MinAge, &MaxAge, &Plusgroup, &MinYear, &MaxYear))
   Rf_error("FLXSA: stock range needs finite min, max, plusgroup, minyear and maxyear");

   //Input Catch Data
   CatchDataR Catch(PROTECT(Rf_duplicate(GET_SLOT(Stock, Rf_install("catch.n"))))); 
   UNPROTECT(1);      
   if (Catch.Error != FiFiErrNull)
      { *err = "could not read catch.n"; return R_NilValue; }

   //Input Tuning Data
   TuningFleetsR TuningData(CPUE, &Catch);       
   if (TuningData.Error != FiFiErrNull)
      { *err = "could not read the indices"; return R_NilValue; }
      
   //Input XSAControls
   ExtendedSurvivorsAnalysisR XSA(Control, PROTECT(Rf_duplicate(GET_SLOT(Stock, Rf_install("m")))), &Catch, &TuningData); 
   UNPROTECT(1);      
   if (XSA.Error != FiFiErrNull)
      { *err = "could not read m, check it covers the ages and years of catch.n"; return R_NilValue; }

   //Run XSA
   //if N & F supplied then do not iterate
  // XSA.InputNF(Stock);


    SEXP v = R_NilValue;   

   if (!XSA.Run()) 
       { *err = "the XSA run failed"; return R_NilValue; }

   //Results  
   if (Rf_isLogical(diags) && !LOGICAL(diags)[0])
      return XSA.ReturnSimple(MaxYear); 
   else
         return XSA.Return(MaxYear); 
   }

extern "C" SEXP runFLXSA(SEXP Stock, SEXP CPUE, SEXP Control, SEXP diags)
   {
   const char *err = NULL;
   SEXP res = runXSA(Stock, CPUE, Control, diags, &err);

   // runXSA() has returned, so its C++ objects are already destroyed
   if (err != NULL)
      Rf_error("FLXSA: %s", err);

   return res;
   }
