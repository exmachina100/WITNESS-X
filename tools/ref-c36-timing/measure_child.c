#define _GNU_SOURCE
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <sched.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <errno.h>
#include <string.h>
static uint64_t ns(struct timespec t) { return (uint64_t)t.tv_sec*1000000000u+t.tv_nsec; }
int main(int argc,char** argv) {
    if(argc<4) return 2;
    int cpu=atoi(argv[1]);
    cpu_set_t set; CPU_ZERO(&set); CPU_SET(cpu,&set);
    // Neither provider gets another core, including any child threads.
    if(sched_setaffinity(0,sizeof(set),&set)!=0) { perror("sched_setaffinity"); return 2; }
    struct timespec start,end;
    clock_gettime(CLOCK_MONOTONIC,&start);
    pid_t child=fork();
    if(child<0)return 3;
    if(child==0) { execvp(argv[3],argv+3); perror("exec"); _exit(127); }
    struct rusage ru;
    int status;
    while(wait4(child,&status,0,&ru)<0) if(errno!=EINTR){perror("wait4");return 4;}
    clock_gettime(CLOCK_MONOTONIC,&end);
    FILE* out=fopen(argv[2],"w"); if(!out)return 5;
    int code=WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);
    fprintf(out,"{\"whole_process_ns\":%llu,\"peak_rss_kib\":%ld,\"exit_code\":%d,\"user_cpu_us\":%lld,\"system_cpu_us\":%lld}\n",(unsigned long long)(ns(end)-ns(start)),ru.ru_maxrss,code,(long long)ru.ru_utime.tv_sec*1000000+ru.ru_utime.tv_usec,(long long)ru.ru_stime.tv_sec*1000000+ru.ru_stime.tv_usec);
    fclose(out);
    return code;
}
