/*
 * Catch the signals that ask RUMDEED to stop: SIGINT (Ctrl+C) and SIGUSR1
 * (slurm, e.g. #SBATCH --signal=USR1@120). The main loop in main.F90 polls
 * get_stop_signal() after each time step and then ends the run in order.
 *
 * This is written in C because the signal numbers depend on the architecture
 * (SIGUSR1 is 10, 16 or 30 on Linux) and only signal.h knows them, and because
 * the Fortran compilers do not share a way to install a signal handler.
 */
#define _POSIX_C_SOURCE 200809L
#include <signal.h>
#include <string.h>

/* Codes returned to Fortran. Keep them in step with main.F90. */
enum { STOP_NONE = 0, STOP_SIGINT = 1, STOP_SIGUSR1 = 2 };

static volatile sig_atomic_t stop_signal = STOP_NONE;

static void stop_handler(int signum)
{
  stop_signal = (signum == SIGINT) ? STOP_SIGINT : STOP_SIGUSR1;
}

/* Returns 0 on success */
int install_stop_signals(void)
{
  struct sigaction action;

  memset(&action, 0, sizeof action);
  action.sa_handler = stop_handler;
  action.sa_flags = SA_RESTART; /* Do not let a signal break file output */
  sigemptyset(&action.sa_mask);

  if (sigaction(SIGINT, &action, NULL) != 0) return 1;
  if (sigaction(SIGUSR1, &action, NULL) != 0) return 1;
  return 0;
}

int get_stop_signal(void)
{
  return stop_signal;
}
