#include "rate_law_tags.hpp"

#include <algorithm>
#include <unordered_map>
#include <utility>

namespace rulemonkey {

namespace {

// What each name a function's expression gives an argument names.
using Env = std::map<std::string, TagTarget>;

// Deeper than any chain of local functions a model writes; a chain that goes
// on is a reference cycle, which the engine refuses at init.
constexpr int kMaxDepth = 64;

const GlobalFunction* local_function(const Model& model, const std::string& name) {
  auto const it = model.function_index.find(name);
  if (it == model.function_index.end())
    return nullptr;
  const GlobalFunction& gf = model.functions[it->second];
  return gf.is_local() ? &gf : nullptr;
}

// What `gf` calls each of its arguments, given the arguments a call passes it
// in the caller's names, by position.
Env callee_env(const GlobalFunction& gf, const std::vector<std::string>& args, const Env& env) {
  Env sub;
  for (std::size_t k = 0; k < gf.argument_names.size() && k < args.size(); ++k) {
    auto const it = env.find(args[k]);
    if (it != env.end())
      sub[gf.argument_names[k]] = it->second;
  }
  return sub;
}

void collect_reads(const Model& model, const std::string& text, const Env& env, int depth,
                   std::set<TagTarget>& out) {
  for (const auto& call : expr::calls_in(text)) {
    if (model.observable_index.count(call.name) != 0U) {
      for (const auto& a : call.args) {
        auto const it = env.find(a);
        if (it != env.end())
          out.insert(it->second);
      }
    } else if (const GlobalFunction* gf = local_function(model, call.name);
               gf != nullptr && depth < kMaxDepth) {
      collect_reads(model, gf->expression_text, callee_env(*gf, call.args, env), depth + 1, out);
    }
  }
}

std::set<TagTarget> reads(const Model& model, const std::string& text, const Env& env, int depth) {
  std::set<TagTarget> out;
  collect_reads(model, text, env, depth, out);
  return out;
}

// A name `env` gives `target`, the first in name order.
std::string name_of(const Env& env, const TagTarget& target) {
  for (const auto& [name, t] : env)
    if (t == target)
      return name;
  return "";
}

// The text a call makes when its function's arguments are passed under the
// function's own names: `f(x,y)` for f(x,y).
std::string call_text(const Model& model, const TaggedCall& call, Env& env) {
  auto const it = model.function_index.find(call.function);
  std::string text = call.function + "(";
  if (it != model.function_index.end()) {
    const GlobalFunction& gf = model.functions[it->second];
    for (std::size_t k = 0; k < gf.argument_names.size(); ++k) {
      const std::string& name = gf.argument_names[k];
      text += (k > 0 ? "," : "") + name;
      auto const bound = call.args.find(name);
      if (bound != call.args.end())
        env[name] = bound->second;
    }
  }
  return text + ")";
}

struct Part {
  std::string text;
  bool divides = false;
  Env env;
  std::set<TagTarget> reads;
};

class Splitter {
public:
  Splitter(const Model& model, RateLawFactors& out) : model_(&model), out_(&out) {}

  // Take `text` apart until each part reads one place at most.  False, with
  // `out_` saying why, when a part that reads two cannot be taken apart.
  bool split(const std::string& text, const Env& env, bool divides, int depth) {
    std::set<TagTarget> r = reads(*model_, text, env, depth);
    if (r.size() <= 1) {
      parts.push_back({text, divides, env, std::move(r)});
      return true;
    }
    auto const factors = expr::split_product(text);
    if (factors.size() > 1)
      return std::all_of(factors.begin(), factors.end(), [&](const expr::ProductFactor& f) {
        return split(f.text, env, divides != f.divides, depth);
      });
    if (auto const call = expr::whole_call(text); call && depth < kMaxDepth) {
      if (const GlobalFunction* gf = local_function(*model_, call->name))
        return split(gf->expression_text, callee_env(*gf, call->args, env), divides, depth + 1);
    }
    auto it = r.begin();
    out_->separable = false;
    out_->first = *it;
    out_->second = *++it;
    out_->first_tag = name_of(env, out_->first);
    out_->second_tag = name_of(env, out_->second);
    out_->unseparable_part = factors.front().text;
    return false;
  }

  std::vector<Part> parts;

private:
  const Model* model_;
  RateLawFactors* out_;
};

} // namespace

std::set<TagTarget> tags_read(const Model& model, const TaggedCall& call) {
  Env env;
  std::string const text = call_text(model, call, env);
  return reads(model, text, env, 0);
}

RateLawFactors factor_rate_law(const Model& model, const std::vector<TaggedCall>& calls) {
  RateLawFactors out;
  Splitter splitter(model, out);
  for (const auto& call : calls) {
    Env env;
    std::string const text = call_text(model, call, env);
    if (!splitter.split(text, env, false, 0))
      return out;
  }

  // Each place's factor, in place order; a place's name is the first name a
  // part reading it gives it.
  std::map<TagTarget, std::size_t> factor_of;
  for (const auto& p : splitter.parts) {
    if (p.reads.empty())
      continue;
    TagTarget const t = *p.reads.begin();
    if (factor_of.count(t) == 0U) {
      factor_of[t] = 0;
      RateLawFactors::Factor f;
      f.target = t;
      f.tag = name_of(p.env, t);
      out.factors.push_back(std::move(f));
    }
  }
  std::sort(out.factors.begin(), out.factors.end(),
            [](const auto& a, const auto& b) { return a.target < b.target; });
  for (std::size_t i = 0; i < out.factors.size(); ++i) {
    factor_of[out.factors[i].target] = i;
    if (i > 0 && out.factors[i].target.pattern == out.factors[i - 1].target.pattern) {
      out.separable = false;
      out.first = out.factors[i - 1].target;
      out.second = out.factors[i].target;
      out.first_tag = out.factors[i - 1].tag;
      out.second_tag = out.factors[i].tag;
      out.factors.clear();
      return out;
    }
  }
  if (out.factors.empty()) {
    RateLawFactors::Factor f;
    for (const auto& p : splitter.parts)
      for (const auto& [name, t] : p.env)
        if (f.tag.empty())
          f.tag = name;
    out.factors.push_back(std::move(f));
  }

  // Each part on its place's factor, written with the factor's name for the
  // place.  Only the arguments of observables and local functions name a
  // place; the arguments of a built-in are expressions.
  auto const names_places = [&model](const std::string& name) {
    return model.observable_index.count(name) != 0U || local_function(model, name) != nullptr;
  };
  for (const auto& p : splitter.parts) {
    RateLawFactors::Factor& f = out.factors[p.reads.empty() ? 0 : factor_of.at(*p.reads.begin())];
    std::unordered_map<std::string, std::string> rename;
    for (const auto& [name, t] : p.env)
      if (t == f.target && name != f.tag)
        rename[name] = f.tag;
    f.parts.push_back(
        {rename.empty() ? p.text : expr::rename_call_args(p.text, names_places, rename),
         p.divides});
  }
  return out;
}

} // namespace rulemonkey
