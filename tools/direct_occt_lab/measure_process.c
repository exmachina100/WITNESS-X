#define _GNU_SOURCE
#include <sched.h>
#include <sys/wait.h>
#include <sys/resource.h>
#include <sys/types.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <errno.h>
#include <time.h>
// Small native launcher measures direct child's peak RSS via wait4. It does
// not put a Python process or interpreter inside the measured child.
int main(int argc,char **argv){
    if(argc<3){fprintf(stderr,"usage: measure_process CPU executable [args...]\n");return 2;}
    int cpu=atoi(argv[1]);cpu_set_t set;CPU_ZERO(&set);CPU_SET(cpu,&set);
    struct timespec a,b;clock_gettime(CLOCK_MONOTONIC,&a);
    pid_t pid=fork();if(pid<0){perror("fork");return 2;}
    if(pid==0){
        if(sched_setaffinity(0,sizeof(set),&set)!=0){perror("sched_setaffinity");_exit(125);}
        execv(argv[2],argv+2);perror("execv");_exit(126);
    }
    int status;struct rusage r;
    if(wait4(pid,&status,0,&r)!=pid){perror("wait4");return 2;}
    clock_gettime(CLOCK_MONOTONIC,&b);
    double ms=1000.0*(b.tv_sec-a.tv_sec)+1e-6*(b.tv_nsec-a.tv_nsec);
    int code=WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);
    fprintf(stderr,"child_exit=%d cpu=%d whole_process_peak_RSS_KiB=%ld user_ms=%.6f sys_ms=%.6f wall_process_ms=%.6f\n",code,cpu,r.ru_maxrss,1000.0*r.ru_utime.tv_sec+0.001*r.ru_utime.tv_usec,1000.0*r.ru_stime.tv_sec+0.001*r.ru_stime.tv_usec,ms);
    return code;
}
