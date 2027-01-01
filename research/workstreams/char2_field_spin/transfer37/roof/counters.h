#include <linux/perf_event.h>
#include <unistd.h>
#include <sys/syscall.h>
#include <sys/ioctl.h>
#include <array>
struct E{const char* name;u64 code;};
constexpr E sets[][3]={
 {{"L2pf_miss_L3",0xff72},{"L2pf_hit_L3",0xff71},{"L1D_miss_L2",0x864}},
 {{"mab",0x5f},{"wcb_full",0x137},{"state_change",0x860}},
 {{"inst",0xc0},{"noretire",0x1bd6},{"branch_miss",0xc3}},
 {{"loadq",0x2ae},{"storeq",0x4ae},{"retireq",0x20af}},
 {{"fpreg",0x20ae},{"fpsched",0x40ae},{"intreg",0x1ae}},
 {{"backend_slots",0x100001ea0},{"frontend_slots",0x1000001a0},{"dtlb_walk",0xf045}},
 {{"dram_fills",0x4844},{"l2_fills",0x144},{"ccx_fills",0x244}},
 {{"dram_demand",0x0843},{"dram_swpf",0x0859},{"dram_hwpf",0x085a}},
 {{"swpf_L1hit",0x152},{"swpf_pending",0x252},{"dtlb_miss",0xff45}},
 {{"loads",0x129},{"stores",0x229},{"fills",0xff44}}
};
struct Sample{u64 n,on,run,v[4];};
struct Counters{
 int fd[4];
 Counters(const E* e){
   for(int i=0;i<4;++i){
    perf_event_attr attr{};attr.size=sizeof(attr);attr.type=PERF_TYPE_RAW;
    attr.config=i?e[i-1].code:0x76;
    attr.exclude_kernel=attr.exclude_hv=1;attr.disabled=i==0;attr.pinned=i==0;
    attr.read_format=PERF_FORMAT_GROUP|PERF_FORMAT_TOTAL_TIME_ENABLED|PERF_FORMAT_TOTAL_TIME_RUNNING;
    fd[i]=syscall(SYS_perf_event_open,&attr,0,-1,i?fd[0]:-1,PERF_FLAG_FD_CLOEXEC);
    if(fd[i]<0){perror("perf_event_open");std::exit(2);}
   }
   if(ioctl(fd[0],PERF_EVENT_IOC_ENABLE,PERF_IOC_FLAG_GROUP)){perror("enable");std::exit(2);}
 }
 Sample get(){
   Sample s;
   if(read(fd[0],&s,sizeof s)!=sizeof s||s.n!=4){perror("read");std::exit(3);}
   return s;
 }
 ~Counters(){for(int i=3;i>=0;--i)close(fd[i]);}
};
