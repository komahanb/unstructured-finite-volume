// Optional LLVM execution. The registry owns native code; Fortran handles
// are checked views. Closing a handle invalidates its copies, which can then
// use the CPU fallback. An executing call owns a shared reference, so closing
// a handle on another thread cannot unmap executing code.
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>
#include <algorithm>
#include <string>
#include <vector>
#include <memory>
#include <mutex>
#include <atomic>
#include <unordered_map>

#ifdef UFVM_LLVM
#include <llvm/ExecutionEngine/Orc/LLJIT.h>
#include <llvm/ExecutionEngine/Orc/ExecutionUtils.h>
#include <llvm/IR/IRBuilder.h>
#include <llvm/IR/Verifier.h>
#include <llvm/IR/Intrinsics.h>
#include <llvm/Analysis/TargetTransformInfo.h>
#include <llvm/Passes/PassBuilder.h>
#include <llvm/Support/TargetSelect.h>
#include <llvm/Support/Host.h>
#include <llvm/Support/raw_ostream.h>
#include <llvm/MC/TargetRegistry.h>
#include <llvm/Target/TargetMachine.h>

namespace {
using namespace llvm;
using Kernel = void (*)(const double *, const double *, const double *, double *, double *);
struct Program { std::unique_ptr<orc::LLJIT> engine; std::vector<Kernel> functions; };
std::mutex registry_mutex;
std::unordered_map<uint64_t,std::shared_ptr<Program>> registry;
uint64_t next_id = 0;
std::atomic<uint64_t> evaluation_count{0}, fallback_count{0};
std::once_flag initialise;

void message(char *out, int capacity, const std::string &s) {
  if (capacity <= 0) return;
  const auto n = std::min<size_t>(s.size(),capacity-1);
  std::memcpy(out,s.data(),n); out[n] = 0;
}
}
#endif

extern "C" int ufvm_llvm_available() {
#ifdef UFVM_LLVM
  return 1;
#else
  return 0;
#endif
}

// Vertex arrays and schedules use Fortran's one-based vertex identifiers.
// Input state components alone are zero based. Per-vertex costs are LLVM
// target-normalised reciprocal-throughput estimates, not elapsed seconds.
extern "C" uint64_t ufvm_llvm_prepare(
    int n, const int *kind, const int *first, const int *second,
    const int *argument, const int *field, const int *order,
    const int *component, const double *coefficient,
    int ns, const int *schedule, int nr, const int *ends, int no, const int *outputs,
    const int *selected, double *cost, char *error, int capacity) {
#ifndef UFVM_LLVM
  if (capacity > 0) error[0] = 0;
  return 0;
#else
  try {
    std::call_once(initialise, [] {
      InitializeNativeTarget(); InitializeNativeTargetAsmPrinter();
      InitializeNativeTargetAsmParser();
    });
    auto created = orc::LLJITBuilder().create();
    if (!created) { message(error,capacity,toString(created.takeError())); return 0; }
    auto program = std::make_shared<Program>();
    program->engine = std::move(*created);
    auto generator = orc::DynamicLibrarySearchGenerator::GetForCurrentProcess(
        program->engine->getDataLayout().getGlobalPrefix());
    if (!generator) { message(error,capacity,toString(generator.takeError())); return 0; }
    program->engine->getMainJITDylib().addGenerator(std::move(*generator));
    auto context = std::make_unique<LLVMContext>();
    auto module = std::make_unique<Module>("ufvm_execution",*context);
    module->setDataLayout(program->engine->getDataLayout());
    module->setTargetTriple(program->engine->getTargetTriple().str());
    auto *real = Type::getDoubleTy(*context);
    auto *pointer = PointerType::getUnqual(*context);
    auto *signature = FunctionType::get(Type::getVoidTy(*context),
        {pointer,pointer,pointer,pointer,pointer},false);
    Function *function=nullptr;
    Value *q=nullptr,*z=nullptr,*x=nullptr,*values=nullptr,*result=nullptr;
    IRBuilder<> b(*context);
    std::vector<Value*> value(n+1,nullptr);
    std::vector<int> region_of(n+1,-1);
    std::vector<std::string> names;
    std::vector<std::vector<Instruction*>> instructions(n);
    std::vector<Function*> owner(n,nullptr);
    int region=0;
    auto constant = [&](double v)->Value* { return ConstantFP::get(real,v); };
    auto address = [&](Value *base,int i)->Value* {
      return b.CreateInBoundsGEP(real,base,b.getInt64(i));
    };
    auto load = [&](Value *base,int i)->Value* { return b.CreateLoad(real,address(base,i)); };
    auto operand = [&](int i)->Value* {
      if (i < 1 || i > n) return nullptr;
      return region_of[i]==region ? value[i] : load(values,i-1);
    };
    auto unary = [&](const char *name,Value *v)->Value* {
      auto callee=module->getOrInsertFunction(name,FunctionType::get(real,{real},false));
      return b.CreateCall(callee,{v});
    };
    if (ns<1 || nr<1 || ends[nr-1]!=ns) { message(error,capacity,"Invalid compilation regions");return 0; }
    for (int r=0;r<nr;++r) if (ends[r] <= (r ? ends[r-1] : 0)) {
      message(error,capacity,"Compilation regions are not increasing");return 0;
    }
    for (int k=0;k<ns;++k) {
      if (k==0 || (region>0 && k==ends[region-1])) {
        names.push_back("ufvm_kernel_"+std::to_string(region));
        function=Function::Create(signature,Function::ExternalLinkage,names.back(),*module);
        function->addFnAttr(Attribute::NoInline);
        auto it=function->arg_begin();q=&*it++;z=&*it++;x=&*it++;values=&*it++;result=&*it++;
        function->addParamAttr(3,Attribute::NoAlias);function->addParamAttr(4,Attribute::NoAlias);
        b.SetInsertPoint(BasicBlock::Create(*context,"entry",function));
      }
      const int i=schedule[k]-1;
      if (i<0 || i>=n) { message(error,capacity,"An execution index is outside the plan"); return 0; }
      Instruction *before=b.GetInsertBlock()->empty() ? nullptr : &b.GetInsertBlock()->back();
      Value *f=nullptr,*s=nullptr,*v=nullptr;
      if (first[i]) f=operand(first[i]);
      if (second[i]) s=operand(second[i]);
      switch (kind[i]) {
      case 1:
        switch(argument[i]) {
        case 1:v=load(q,component[i]);break;
        case 2:v=load(z,field[i]-1);break;
        case 3:v=constant(0.0);break;
        case 4:v=load(x,field[i]-1);break;
        default:message(error,capacity,"Unknown input kind");return 0;
        } break;
      case 2:v=constant(coefficient[i]);break;
      case 3:v=b.CreateFAdd(f,s);break;
      case 4:v=b.CreateFSub(f,s);break;
      case 5:v=b.CreateFMul(f,s);break;
      case 6:v=b.CreateFDiv(f,s);break;
      case 7: {
        auto *powi=Intrinsic::getDeclaration(module.get(),Intrinsic::powi,{real,b.getInt32Ty()});
        const double exponent=std::round(coefficient[i]);
        if (!std::isfinite(exponent) || exponent<std::numeric_limits<int>::min() || exponent>std::numeric_limits<int>::max()) {
          message(error,capacity,"Integer exponent is outside the native instruction range");return 0;
        }
        v=b.CreateCall(powi,{f,b.getInt32(static_cast<int>(exponent))});break;
      }
      case 8: {
        auto pow=module->getOrInsertFunction("pow",FunctionType::get(real,{real,real},false));
        v=b.CreateCall(pow,{f,constant(coefficient[i])});break;
      }
      case 9:
        switch(order[i]) {
        case 1:v=unary("sin",f);break;
        case 2:v=unary("cos",f);break;
        case 3:v=unary("exp",f);break;
        case 4:v=unary("log",f);break;
        case 5:v=unary("sqrt",f);break;
        case 6:v=b.CreateSelect(b.CreateFCmpOGE(f,constant(0.0)),constant(1.0),constant(0.0));break;
        case 7:v=b.CreateSelect(b.CreateFCmpOGT(f,constant(0.0)),f,constant(0.0));break;
        default:message(error,capacity,"Unknown elementary function");return 0;
        } break;
      default:message(error,capacity,"This instruction requires the reference CPU backend");return 0;
      }
      value[i+1]=v;region_of[i+1]=region;owner[i]=function;
      b.CreateStore(v,address(values,i));
      auto at=before ? std::next(before->getIterator()) : b.GetInsertBlock()->begin();
      for (;at!=b.GetInsertBlock()->end();++at) instructions[i].push_back(&*at);
      if (k+1==ends[region]) {
        for (int o=0;o<no;++o) if (selected[o]) {
          if (outputs[o]<1 || outputs[o]>n) { message(error,capacity,"Output outside plan");return 0; }
          if (region_of[outputs[o]]==region) b.CreateStore(operand(outputs[o]),address(result,o));
        }
        b.CreateRetVoid();++region;
      }
    }
    for (int o=0;o<no;++o) if (selected[o] && region_of[outputs[o]]<0) {
      message(error,capacity,"A demanded output is absent from the schedule");return 0;
    }
    std::string diagnostic; raw_string_ostream diagnostics(diagnostic);
    if (verifyModule(*module,&diagnostics)) { message(error,capacity,diagnostics.str());return 0; }
    std::string target_error;
    auto *target=TargetRegistry::lookupTarget(module->getTargetTriple(),target_error);
    if (!target) { message(error,capacity,target_error);return 0; }
    StringMap<bool> features; sys::getHostCPUFeatures(features);
    std::string feature_string;
    for (auto &f:features) { if (!feature_string.empty()) feature_string+=","; feature_string+=(f.second?"+":"-")+f.first().str(); }
    TargetOptions options;
    std::unique_ptr<TargetMachine> machine(target->createTargetMachine(
        module->getTargetTriple(),sys::getHostCPUName(),feature_string,options,Reloc::PIC_));
    if (!machine) { message(error,capacity,"LLVM could not create the host target machine");return 0; }
    {
    std::unique_ptr<TargetTransformInfo> tti;
    Function *cost_function=nullptr;
    std::fill(cost,cost+n,0.0);
    for (int i=0;i<n;++i) for (auto *instruction:instructions[i]) {
      if (owner[i]!=cost_function) {
        cost_function=owner[i];tti=std::make_unique<TargetTransformInfo>(machine->getTargetTransformInfo(*cost_function));
      }
      auto estimate=tti->getInstructionCost(instruction,TargetTransformInfo::TCK_RecipThroughput).getValue();
      if (!estimate) { cost[i]=-1.0;break; }
      cost[i]+=static_cast<double>(*estimate);
    }
    LoopAnalysisManager loops; FunctionAnalysisManager functions;
    CGSCCAnalysisManager cgscc; ModuleAnalysisManager modules;
    PassBuilder passes(machine.get());
    passes.registerModuleAnalyses(modules);passes.registerCGSCCAnalyses(cgscc);
    passes.registerFunctionAnalyses(functions);passes.registerLoopAnalyses(loops);
    passes.crossRegisterProxies(loops,functions,cgscc,modules);
    auto pipeline=passes.buildPerModuleDefaultPipeline(OptimizationLevel::O2);
    pipeline.run(*module,modules);
    } // Destroy analyses while the IR they describe is still owned here.
    if (auto failure=program->engine->addIRModule(orc::ThreadSafeModule(std::move(module),std::move(context)))) {
      message(error,capacity,toString(std::move(failure)));return 0;
    }
    for (const auto &name:names) {
      auto symbol=program->engine->lookup(name);
      if (!symbol) { message(error,capacity,toString(symbol.takeError()));return 0; }
      program->functions.push_back(symbol->toPtr<Kernel>());
    }
    std::lock_guard<std::mutex> lock(registry_mutex);
    const auto id=++next_id;registry.emplace(id,std::move(program));
    message(error,capacity,"");return id;
  } catch (const std::exception &e) { message(error,capacity,e.what());return 0; }
#endif
}

extern "C" int ufvm_llvm_evaluate(uint64_t id,const double *q,const double *z,
    const double *x,double *values,double *outputs) {
#ifdef UFVM_LLVM
  std::shared_ptr<Program> program;
  { std::lock_guard<std::mutex> lock(registry_mutex);
    auto found=registry.find(id);if (found==registry.end()) return 0;program=found->second; }
  for (auto kernel:program->functions) kernel(q,z,x,values,outputs);
  ++evaluation_count;return 1;
#else
  return 0;
#endif
}

extern "C" void ufvm_llvm_close(uint64_t id) {
#ifdef UFVM_LLVM
  std::lock_guard<std::mutex> lock(registry_mutex);registry.erase(id);
#endif
}

extern "C" int ufvm_llvm_programs() {
#ifdef UFVM_LLVM
  std::lock_guard<std::mutex> lock(registry_mutex);return static_cast<int>(registry.size());
#else
  return 0;
#endif
}

extern "C" int ufvm_llvm_present(uint64_t id) {
#ifdef UFVM_LLVM
  std::lock_guard<std::mutex> lock(registry_mutex);return registry.count(id)!=0;
#else
  return 0;
#endif
}

extern "C" uint64_t ufvm_llvm_evaluations() {
#ifdef UFVM_LLVM
  return evaluation_count.load();
#else
  return 0;
#endif
}
extern "C" void ufvm_llvm_fallback() {
#ifdef UFVM_LLVM
  ++fallback_count;
#endif
}
extern "C" uint64_t ufvm_llvm_fallbacks() {
#ifdef UFVM_LLVM
  return fallback_count.load();
#else
  return 0;
#endif
}
