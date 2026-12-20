/*--------------------------------------------------------------------------*/
/*------------------------------ File core.h -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file that includes the core of PBeFS, i.e., what does not depend
 * on the kind of search: the helpers and the parameters of the parallel
 * searches [see SearchUtils.h], the incumbent and the pools that their
 * workers share [see Incumbent.h and Pools.h], the parameters read by
 * their names [see Params.h], the observers of the searches [see
 * SearchObserver.h and TraceRecorder.h], and the events of a model and
 * their class for a search [see ModelEvents.h]. The workers run on the
 * executors of ADS and exchange their messages through its mailboxes,
 * those of the processes of MPI included.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ DEFINITIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __PBeFS_core
 #define __PBeFS_core
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PBeFS/core/Incumbent.h"

#include "PBeFS/core/ModelEvents.h"

#include "PBeFS/core/Params.h"

#include "PBeFS/core/Pools.h"

#include "PBeFS/core/Result.h"

#include "PBeFS/core/SearchModel.h"

#include "PBeFS/core/SearchObserver.h"

#include "PBeFS/core/SearchUtils.h"

#include "PBeFS/core/TraceRecorder.h"

#include "PBeFS/core/Value.h"

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_core */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File core.h -----------------------------*/
/*--------------------------------------------------------------------------*/
