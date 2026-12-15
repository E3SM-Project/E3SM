#include "share/io/eamxx_dexpr_diags.hpp"

#include "share/physics/physics_constants.hpp"

#include <dexpr/ast.hpp>
#include <dexpr/lexer.hpp>
#include <dexpr/parser.hpp>
#include <dexpr/supported_functions.hpp>
#include <dexpr/tokens.hpp>

#include <ekat_assert.hpp>

#include <map>
#include <string>
#include <type_traits>
#include <vector>

namespace scream {

namespace {

using dexpr::TokenTypes;
namespace ast = dexpr::ast;

// ---------------------------------------------------------------------------
// Small helpers over the AST
// ---------------------------------------------------------------------------

template<typename Node>
const Node* as (const ast::Expression& e) {
  return e.visit([](const auto& node) -> const Node* {
    if constexpr (std::is_same_v<std::decay_t<decltype(node)>,Node>) {
      return &node;
    } else {
      return nullptr;
    }
  });
}

[[noreturn]] void unsupported (const std::string& what, const ast::Expression& e)
{
  EKAT_ERROR_MSG (
      "Error! Unsupported expression: " + what + ".\n"
      " - subexpression: " + ast::to_string(e) + "\n"
      " - for the diagnostics EAMxx can build from an expression, see\n"
      "   components/eamxx/docs/user/diags/expressions.md\n");
  throw std::logic_error("unreachable"); // EKAT_ERROR_MSG already threw
}

// A call is a FuncExpression. Its 'function' is an Identifier for 'f(..)',
// and a Dot binary expression for a method call 'X.f(..)', in which case the
// receiver and method name have to be dug back out.
struct Call {
  const ast::Expression* receiver = nullptr; // nullptr for 'f(..)'
  std::string name;
  std::vector<const ast::Expression*> positional;
  std::map<std::string,const ast::Expression*> keywords;
};

// Returns false if 'e' is not a call (of either form) at all.
bool as_call (const ast::Expression& e, Call& call)
{
  const auto* fn = as<ast::FuncExpression>(e);
  if (fn==nullptr) {
    return false;
  }
  if (const auto* name = as<ast::Identifier>(*fn->function)) {
    call.name = name->value;
  } else {
    const auto* dot = as<ast::BinaryExpression>(*fn->function);
    if (dot==nullptr or dot->op!=TokenTypes::Dot) {
      return false;
    }
    const auto* method = as<ast::Identifier>(*dot->right);
    if (method==nullptr) {
      return false;
    }
    call.receiver = dot->left.get();
    call.name     = method->value;
  }

  for (const auto& arg : fn->args) {
    // A keyword argument is an Assign whose lhs is a name. Anything else is
    // positional, including 'f(1=2)', which validate_calls() rejects on arity.
    const auto* assign = as<ast::BinaryExpression>(*arg);
    const auto* kw = assign!=nullptr && assign->op==TokenTypes::Assign
                   ? as<ast::Identifier>(*assign->left)
                   : nullptr;
    if (kw!=nullptr) {
      call.keywords[kw->value] = assign->right.get();
    } else {
      call.positional.push_back(arg.get());
    }
  }
  return true;
}

// The name a subexpression is known by. Anything but a plain field name comes
// back parenthesized, e.g. "(qc+qv)" -- the name create_diagnostic() resolves
// later, and the resulting field's name. dexpr renders it, so it round-trips.
std::string name_of (const ast::Expression& e) {
  return ast::to_string(e);
}

// A numeric literal, possibly negated (dexpr parses -2 as a unary minus applied to 2)
bool is_number (const ast::Expression& e) {
  const auto* u = as<ast::UnaryExpression>(e);
  const auto& n = (u!=nullptr and u->op==TokenTypes::Minus) ? *u->right : e;
  return as<ast::IntegerLiteral>(n)!=nullptr or as<ast::FloatLiteral>(n)!=nullptr;
}

// The name of an operand. Same as name_of(), except that a negated numeric literal,
// which dexpr renders as "(-2)", is returned as "-2", so that diags read it as a number
std::string operand_name (const ast::Expression& e) {
  const auto* u = as<ast::UnaryExpression>(e);
  if (u!=nullptr and is_number(e)) {
    return "-" + ast::to_string(*u->right);
  }
  return name_of(e);
}

// dexpr renders literals: a FloatLiteral keeps a double, not its lexeme, and
// dexpr prints the shortest form that reads back.
std::string literal_str (const ast::Expression& e)
{
  if (as<ast::IntegerLiteral>(e) or as<ast::FloatLiteral>(e)) {
    return ast::to_string(e);
  }
  if (const auto* s = as<ast::StringLiteral>(e)) {
    return s->value;
  }
  unsupported("expected a literal",e);
}

int int_arg (const ast::Expression& e, const std::string& ctx)
{
  const auto* i = as<ast::IntegerLiteral>(e);
  if (i==nullptr) {
    // A negative index parses as unary minus
    const auto* u = as<ast::UnaryExpression>(e);
    if (u!=nullptr and u->op==TokenTypes::Minus) {
      const auto* inner = as<ast::IntegerLiteral>(*u->right);
      if (inner!=nullptr) {
        return -inner->value;
      }
    }
    unsupported(ctx + " must be an integer",e);
  }
  return i->value;
}

std::string string_arg (const ast::Expression& e, const std::string& ctx)
{
  const auto* s = as<ast::StringLiteral>(e);
  if (s==nullptr) {
    unsupported(ctx + " must be a quoted string",e);
  }
  return s->value;
}

const ast::Expression* keyword (const Call& call, const std::string& name)
{
  auto it = call.keywords.find(name);
  return it==call.keywords.end() ? nullptr : it->second;
}

// A quoted string among a fixed set of choices
std::string choice_arg (const ast::Expression& e, const std::string& ctx,
                        const std::vector<std::string>& choices)
{
  const auto value = string_arg(e,ctx);
  std::string valid;
  for (const auto& c : choices) {
    if (c==value) {
      return value;
    }
    valid += (valid.empty() ? "'" : ", '") + c + "'";
  }
  unsupported(ctx + " must be one of " + valid,e);
}

// An integer literal, possibly negated
bool is_integer (const ast::Expression& e) {
  const auto* u = as<ast::UnaryExpression>(e);
  const auto& n = (u!=nullptr and u->op==TokenTypes::Minus) ? *u->right : e;
  return as<ast::IntegerLiteral>(n)!=nullptr;
}

// Whether e only has numbers and named physical constants (Rair, P0, ...), and + - * /
// (and negation) between them: it is a constant, whose value is known without any data
bool is_constant_expr (const ast::Expression& e)
{
  if (is_number(e)) {
    return true;
  }
  if (const auto* id = as<ast::Identifier>(e)) {
    return physics::parse_constant<Real>(id->value).has_value();
  }
  if (const auto* u = as<ast::UnaryExpression>(e)) {
    // Negation (a negated literal is a number, handled above)
    return u->op==TokenTypes::Minus and is_constant_expr(*u->right);
  }
  if (const auto* b = as<ast::BinaryExpression>(e)) {
    const auto op = b->op;
    return (op==TokenTypes::Plus or op==TokenTypes::Minus or
            op==TokenTypes::Asterisk or op==TokenTypes::Slash) and
           is_constant_expr(*b->left) and is_constant_expr(*b->right);
  }
  return false;
}

// pow(X,p) and X**p, for FieldPow. Either the base is a field and the exponent is a constant, or
// the other way around, or both are constants (e.g., pow(2,1/3)). A constant is a number ('-0.5'),
// a fraction of two integers ('1/3', for the exponent), which FieldPow takes exactly, or a
// physical constant, or an expression of them ('Rair/Cpair'). The fraction of two integers is the only division that is a fraction:
// 'X**(1/3)' works, while X**1/3 is (X**1)/3, as usual.
void translate_pow (const ast::Expression& base, const ast::Expression& exponent,
                    const ast::Expression& self, std::string& diag_name,
                    ekat::ParameterList& params)
{
  std::string expo;
  const auto* frac = as<ast::BinaryExpression>(exponent);
  if (is_constant_expr(base) and not is_constant_expr(exponent)) {
    // A constant raised to a field, e.g. 10**(diag_equiv_reflectivity/10)
    expo = operand_name(exponent);
  } else if (is_number(exponent)) {
    expo = operand_name(exponent);
  } else if (frac!=nullptr and frac->op==TokenTypes::Slash and
             is_integer(*frac->left) and is_integer(*frac->right)) {
    expo = operand_name(*frac->left) + "/" + operand_name(*frac->right);
  } else if (is_constant_expr(exponent)) {
    // A constant goes down by name, like an operand
    expo = operand_name(exponent);
  } else {
    unsupported("the exponent of a power of a field must be a number, a fraction of two integers, "
                "or a constant (a physical constant, or an expression of them)",self);
  }
  diag_name = "FieldPow";
  params.set<std::string>("base",operand_name(base));
  params.set<std::string>("exponent",expo);
}

// ---------------------------------------------------------------------------
// Translation: one AST node -> one diagnostic
// ---------------------------------------------------------------------------
// Only the root is translated. Operands go down by name, and the customer
// resolving dependencies brings them back here one at a time.

std::string comparison_to_cmp (TokenTypes op)
{
  switch (op) {
    case TokenTypes::GreaterThan:  return "gt";
    case TokenTypes::GreaterEqual: return "ge";
    case TokenTypes::LessThan:     return "lt";
    case TokenTypes::LessEq:       return "le";
    case TokenTypes::Equal:        return "eq";
    case TokenTypes::NotEqual:     return "ne";
    default:                       return "";
  }
}

std::string binary_op_to_diag_op (TokenTypes op)
{
  switch (op) {
    case TokenTypes::Plus:     return "plus";
    case TokenTypes::Minus:    return "minus";
    case TokenTypes::Asterisk: return "times";
    case TokenTypes::Slash:    return "over";
    default:                   return "";
  }
}

// Unary minus, as '-X' or the '-f2' in '-f2*f3'. No diagnostic negates a
// field, but BinaryOp multiplies one by a scalar literal, so '-X' is '(-1)*X'.
// TODO: implement translation for other unary operators asap
void translate_unary (const ast::UnaryExpression& e, const ast::Expression& self,
                      std::string& diag_name, ekat::ParameterList& params)
{
  // dexpr's only other prefix operator is '!', which has no diagnostic.
  if (e.op!=TokenTypes::Minus) {
    unsupported("no diagnostic implements the unary operator '" +
                dexpr::unary_op_to_string(e.op) + "'",self);
  }

  diag_name = "BinaryOp";
  params.set<std::string>("arg1","-1");
  params.set<std::string>("arg2",operand_name(*e.right));
  params.set<std::string>("binary_op","times");
}

void translate_binary (const ast::BinaryExpression& e, const ast::Expression& self,
                       std::string& diag_name, ekat::ParameterList& params)
{
  // Called on the ROOT of a whole field_names entry, and dexpr roots an
  // expression at its LOWEST-precedence operator -- which need not be an
  // arithmetic one, since EVERY infix operator builds a BinaryExpression:
  // comparisons, 'and'/'or', '**' and '.' included. So arriving here means
  // "the request is an infix expression", not "the request is arithmetic",
  // and e.op still has to be checked.
  //
  // Concretely, the two non-arithmetic ops handled below are reached by
  //   field_names: [T_mid<273]      -> root is BinaryExpression{LessThan}
  //   field_names: [T_mid.mean]     -> root is BinaryExpression{Dot}
  // Both parse; neither names something we can compute. Note a comparison
  // written where it belongs, inside where(..), is consumed by translate_method
  // and never reaches this function -- which is why the error below can safely
  // say the comparison is in the wrong place.
  if (e.op==TokenTypes::Exp) {
    translate_pow(*e.left,*e.right,self,diag_name,params);
    return;
  }

  const auto op = binary_op_to_diag_op(e.op);
  if (op=="") {
    if (comparison_to_cmp(e.op)!="") {
      unsupported("a comparison is only meaningful inside where(..), "
                  "as in 'T_mid.where(T_mid<273)'",self);
    }
    if (e.op==TokenTypes::Dot) {
      unsupported("attribute access with no call; EAMxx has no attributes, "
                  "only methods, so this needs '(..)'",self);
    }
    unsupported("no diagnostic implements the operator '" +
                dexpr::binary_op_to_string(e.op) + "'",self);
  }

  diag_name = "BinaryOp";
  params.set<std::string>("arg1",operand_name(*e.left));
  params.set<std::string>("arg2",operand_name(*e.right));
  params.set<std::string>("binary_op",op);
}

// ---------------------------------------------------------------------------
// The EAMxx vocabulary -- TODO: REDO!
// ---------------------------------------------------------------------------
// Named after xarray where there is an honest analogue. Lives here, not in
// share/dexpr: dexpr owns the grammar, we own the vocabulary.
//
// Sits above translate_function/method() because the two are a pair -- every entry here
// needs a case there. Nothing enforces that, so an entry added without its case
// is caught only when a user first writes that function, as the "registered but
// not translated" error at the end of translate_function/method().
//
// Each entry is a dexpr::FunctionSpec, whose fields are:
//   name            the name, as written in 'X.name(..)' or 'name(..)'
//   desc            one line, shown in error messages and by the dexpr tool
//   min/max_positional  how many POSITIONAL args the call takes. A method's
//                   receiver X is not one of them, so 'X.mean("lev")' has one,
//                   while 'log(X)' has one too.
//   keywords        the accepted 'kw=value' arguments, as {name,required}
//                   pairs. 'true' means the call is invalid without it;
//                   'false' means optional. A keyword not listed here is
//                   rejected, so this doubles as the spell-checker.
//   example         a call that must parse and match this spec.
//                   validate_registry() runs it, so a spec cannot lie about
//                   its own form, arity or keywords.
//   form            Method ('X.f(..)', the default) or Function ('f(..)').
//                   Each name takes one form only, and the other is rejected.
// TODO: Let's rethink how a vocab shall be introduced and maintained ... below is fugly
const dexpr::FunctionRegistry& eamxx_registry ()
{
  static const dexpr::FunctionRegistry reg = [] {
    dexpr::FunctionRegistry r;

    r.add({.name = "isel",
           .desc = "value at a vertical index; -1 is the bottom level",
           .min_positional = 0, .max_positional = 0,
           .keywords = {{"lev",true}},
           .example = "T_mid.isel(lev=10)"});
    r.add({.name = "interp",
           .desc = "value interpolated to a pressure or height coordinate",
           .min_positional = 0, .max_positional = 0,
           .keywords = {{"p_mid",false},{"z_mid",false},{"units",false},{"reference",false}},
           .example = "T_mid.interp(p_mid=500,units='hPa')"});
    r.add({.name = "mean",
           .desc = "average over 'col' (area weighted) or 'lev'; over 'lev', optionally weighted by a field",
           .min_positional = 1, .max_positional = 1,
           .keywords = {{"weights",false}},
           .example = "T_mid.mean('lev',weights=pseudo_density)"});
    r.add({.name = "sum",
           .desc = "sum over 'lev', optionally weighted by a field",
           .min_positional = 1, .max_positional = 1,
           .keywords = {{"weights",false}},
           .example = "T_mid.sum('lev',weights=dz)"});
    r.add({.name = "broadcast_like",
           .desc = "value repeated along the dims of another field that it lacks",
           .min_positional = 1, .max_positional = 1,
           .keywords = {},
           .example = "dp.broadcast_like(T_mid)"});
    r.add({.name = "where",
           .desc = "keep values where a condition holds",
           .min_positional = 1, .max_positional = 1,
           .keywords = {},
           .example = "T_mid.where(qv>0.01)"});
    r.add({.name = "derivative",
           .desc = "vertical derivative w.r.t. 'p_mid' or 'z_mid'",
           .min_positional = 1, .max_positional = 1,
           .keywords = {},
           .example = "T_mid.derivative('p_mid')"});
    r.add({.name = "histogram",
           .desc = "counts per bin, given the bin edges",
           .min_positional = 0, .max_positional = 0,
           .keywords = {{"bins",true}},
           .example = "T_mid.histogram(bins=[0,1,2])"});
    r.add({.name = "zonal_mean",
           .desc = "average within latitude bands",
           .min_positional = 0, .max_positional = 0,
           .keywords = {{"bins",true}},
           .example = "T_mid.zonal_mean(bins=20)"});
    r.add({.name = "shift",
           .desc = "value at a previous time step; only time=1 is available",
           .min_positional = 0, .max_positional = 0,
           .keywords = {{"time",true}},
           .example = "T_mid.shift(time=1)"});
    r.add({.name = "searchsorted",
           .desc = "per column, the index of the first level past a target pressure or height",
           .min_positional = 1, .max_positional = 1,
           .keywords = {{"units",false}},
           .example = "p_mid.searchsorted(500,units='hPa')"});
    r.add({.name = "aerocom_weights",
           .desc = "per level, the AeroCom cloud-top ('top') or cloud-bottom ('bot') weights, for a 'phase' if given",
           .min_positional = 1, .max_positional = 1,
           .keywords = {{"phase",false}},
           .example = "cldfrac_tot.aerocom_weights('top')"});
    r.add({.name = "over_dt",
           .desc = "value divided by the time step",
           .min_positional = 0, .max_positional = 0,
           .keywords = {},
           .example = "T_mid.over_dt()"});
    r.add({.name = "tend",
           .desc = "tendency over the time step, i.e. (X-X.shift(time=1)).over_dt()",
           .min_positional = 0, .max_positional = 0,
           .keywords = {},
           .example = "T_mid.tend()"});

    // Elementwise math, written as functions: f(X), not X.f().
    // 'invalid' and 'units' are documented in UnaryMath's header.
    using dexpr::CallForm;
    r.add({.name = "log",
           .desc = "natural logarithm of a dimensionless field",
           .min_positional = 1, .max_positional = 1,
           .keywords = {{"invalid",false},{"units",false}},
           .example = "log(qv,invalid='mask')",
           .form = CallForm::Function});
    r.add({.name = "exp",
           .desc = "exponential of a dimensionless field",
           .min_positional = 1, .max_positional = 1,
           .keywords = {{"units",false}},
           .example = "exp(-qv)",
           .form = CallForm::Function});
    r.add({.name = "sqrt",
           .desc = "square root",
           .min_positional = 1, .max_positional = 1,
           .keywords = {{"invalid",false}},
           .example = "sqrt(qv)",
           .form = CallForm::Function});
    r.add({.name = "abs",
           .desc = "absolute value",
           .min_positional = 1, .max_positional = 1,
           .keywords = {},
           .example = "abs(omega)",
           .form = CallForm::Function});

    r.add({.name = "pow",
           .desc = "field to a constant power: a number, a fraction n/d, or a constant like Rair/Cpair; same as X**p",
           .min_positional = 2, .max_positional = 2,
           .keywords = {{"invalid",false}},
           .example = "pow(p_mid/P0,1/3)",
           .form = CallForm::Function});

    // Each example must parse, match the spec that declared it, and call it.
    // A wrong arity or keyword fails here, not when a user first writes it.
    dexpr::validate_registry(r);
    return r;
  }();
  return reg;
}

// A call written 'f(..)'. validate_calls() checked the form, arity and keywords.
void translate_function (const Call& call, const ast::Expression& self,
                         std::string& diag_name, ekat::ParameterList& params)
{
  if (call.name=="log" or call.name=="exp" or call.name=="sqrt" or
      call.name=="abs" or call.name=="pow") {
    if (call.name=="pow") {
      translate_pow(*call.positional[0],*call.positional[1],self,diag_name,params);
    } else {
      diag_name = "UnaryMath";
      params.set<std::string>("op",call.name);
      params.set<std::string>("field_name",operand_name(*call.positional[0]));
    }
    if (const auto* invalid = keyword(call,"invalid")) {
      params.set<std::string>("invalid",choice_arg(*invalid,"'invalid'",{"nan","mask"}));
    }
    if (const auto* units = keyword(call,"units")) {
      params.set<std::string>("units",choice_arg(*units,"'units'",{"check","ignore"}));
    }
    return;
  }

  // validate_calls() rejects unknown names, so this means the registry and the
  // cases above have drifted apart.
  EKAT_ERROR_MSG (
      "Error! Internal error: '" + call.name + "' is registered but not translated.\n"
      " - expression: " + ast::to_string(self) + "\n");
}

// A call written 'X.f(..)'. validate_calls() checked the form, arity and keywords.
void translate_method (const Call& call, const ast::Expression& self,
                       std::string& diag_name, ekat::ParameterList& params)
{
  const auto operand = name_of(*call.receiver);
  params.set<std::string>("field_name",operand);

  if (call.name=="isel") {
    // xarray indexing: negative counts from the end. Only -1 resolves without
    // knowing the level count. lev=0 is the model top.
    const auto idx = int_arg(*keyword(call,"lev"),"the 'lev' index");
    std::string location;
    if (idx==-1) {
      location = "model_bot";
    } else {
      EKAT_REQUIRE_MSG (idx>=0,
          "Error! Invalid vertical index in isel().\n"
          " - expression: " + ast::to_string(self) + "\n"
          " - input: " + std::to_string(idx) + "\n"
          " - only -1 (the bottom level) is supported as a negative index,\n"
          "   since the others cannot be resolved without the level count.\n");
      location = "lev_" + std::to_string(idx);
    }
    diag_name = "FieldAtLevel";
    params.set<std::string>("vertical_location",location);
    return;
  }

  if (call.name=="interp") {
    const auto* plev = keyword(call,"p_mid");
    const auto* z    = keyword(call,"z_mid");
    EKAT_REQUIRE_MSG ((plev!=nullptr) != (z!=nullptr),
        "Error! interp() takes exactly one of 'p_mid' or 'z_mid'.\n"
        " - expression: " + ast::to_string(self) + "\n");

    diag_name = "FieldVerticalInterp";
    const auto* units = keyword(call,"units");
    if (plev!=nullptr) {
      EKAT_REQUIRE_MSG (keyword(call,"reference")==nullptr,
          "Error! 'reference' applies to interp(z_mid=..), not interp(p_mid=..).\n"
          " - expression: " + ast::to_string(self) + "\n");
      params.set<std::string>("vertical_coordinate","p");
      params.set<std::string>("value",literal_str(*plev));
      params.set<std::string>("units",
          units==nullptr ? std::string("Pa") : string_arg(*units,"'units'"));
    } else {
      const auto* ref = keyword(call,"reference");
      const auto reference = ref==nullptr ? std::string("sealevel") : string_arg(*ref,"'reference'");
      EKAT_REQUIRE_MSG (reference=="sealevel" or reference=="surface",
          "Error! Invalid reference in interp(z_mid=..).\n"
          " - expression: " + ast::to_string(self) + "\n"
          " - reference: " + reference + "\n"
          " - valid options: sealevel, surface\n");
      params.set<std::string>("vertical_coordinate",reference=="sealevel" ? "z" : "height");
      params.set<std::string>("value",literal_str(*z));
      params.set<std::string>("units",
          units==nullptr ? std::string("m") : string_arg(*units,"'units'"));
    }
    return;
  }

  if (call.name=="mean" or call.name=="sum") {
    const auto dim = string_arg(*call.positional[0],"the dimension");
    const auto* weights = keyword(call,"weights");

    if (dim=="col") {
      EKAT_REQUIRE_MSG (call.name=="mean",
          "Error! Only an average is available over 'col'.\n"
          " - expression: " + ast::to_string(self) + "\n");
      EKAT_REQUIRE_MSG (weights==nullptr,
          "Error! Averaging over 'col' is always area weighted; 'weights' does not apply.\n"
          " - expression: " + ast::to_string(self) + "\n");
      diag_name = "HorizAvg";
      return;
    }

    EKAT_REQUIRE_MSG (dim=="lev",
        "Error! Unknown dimension in " + call.name + "().\n"
        " - expression: " + ast::to_string(self) + "\n"
        " - input: '" + dim + "'\n"
        " - valid dimensions: 'col', 'lev'\n");

    diag_name = "VertContract";
    params.set<std::string>("contract_method",call.name=="mean" ? "avg" : "sum");
    if (weights!=nullptr) {
      if (as<ast::StringLiteral>(*weights)!=nullptr) {
        // 'dp' or 'dz': the layer's mass (dp/g) or thickness
        params.set<std::string>("weighting_method",string_arg(*weights,"'weights'"));
      } else {
        // A field or expression. Like the receiver, it goes down by name.
        EKAT_REQUIRE_MSG (not is_number(*weights),
            "Error! 'weights' takes 'dp', 'dz', or a field, not a number.\n"
            " - expression: " + ast::to_string(self) + "\n");
        params.set<std::string>("weight_name",name_of(*weights));
      }
    }
    return;
  }

  if (call.name=="broadcast_like") {
    // The target is only used for its layout. Like the receiver, it goes down by name.
    diag_name = "FieldBroadcast";
    params.set<std::string>("target_name",name_of(*call.positional[0]));
    return;
  }

  if (call.name=="where") {
    const auto& cond = *call.positional[0];
    const auto* cmp = as<ast::BinaryExpression>(cond);
    EKAT_REQUIRE_MSG (cmp!=nullptr and comparison_to_cmp(cmp->op)!="",
        "Error! where() takes a single comparison.\n"
        " - expression: " + ast::to_string(self) + "\n"
        " - condition: " + ast::to_string(cond) + "\n"
        " - valid comparisons: >, >=, <, <=, ==, !=\n"
        " - note: 'and'/'or' are not supported; chain where(..) calls instead.\n");

    // ConditionalSampling compares a field (lhs) with a field or a number (rhs)
    EKAT_REQUIRE_MSG (not is_number(*cmp->left),
        "Error! In where(), the lhs of the comparison must be a field.\n"
        " - expression: " + ast::to_string(self) + "\n"
        " - condition: " + ast::to_string(cond) + "\n");

    diag_name = "ConditionalSampling";
    params.set<std::string>("condition_lhs",name_of(*cmp->left));
    params.set<std::string>("condition_cmp",comparison_to_cmp(cmp->op));
    params.set<std::string>("condition_rhs",operand_name(*cmp->right));
    return;
  }

  if (call.name=="derivative") {
    const auto wrt = string_arg(*call.positional[0],"the coordinate");
    EKAT_REQUIRE_MSG (wrt=="p_mid" or wrt=="z_mid",
        "Error! Unknown coordinate in derivative().\n"
        " - expression: " + ast::to_string(self) + "\n"
        " - input: '" + wrt + "'\n"
        " - valid coordinates: 'p_mid', 'z_mid'\n");
    diag_name = "VertDerivative";
    params.set<std::string>("derivative_method",wrt=="p_mid" ? "p" : "z");
    return;
  }

  if (call.name=="histogram") {
    const auto* bins = as<ast::ArrayExpression>(*keyword(call,"bins"));
    EKAT_REQUIRE_MSG (bins!=nullptr and bins->elements.size()>=2,
        "Error! histogram() takes 'bins', an array of at least two edges.\n"
        " - expression: " + ast::to_string(self) + "\n");
    // As in numpy and xhistogram, n edges make n-1 bins, the last one closed.
    // The diag splits the edges on '_' and reads each one as a number, so
    // signs and exponents are fine as dexpr renders them (e.g., -2, 1e-05)
    std::string config;
    for (size_t i=0; i<bins->elements.size(); ++i) {
      const auto& edge = *bins->elements[i];
      EKAT_REQUIRE_MSG (is_number(edge),
          "Error! Histogram bin edges must be numbers.\n"
          " - expression: " + ast::to_string(self) + "\n"
          " - edge: " + ast::to_string(edge) + "\n");
      config += (i==0 ? "" : "_") + operand_name(edge);
    }
    diag_name = "Histogram";
    params.set<std::string>("bin_configuration",config);
    return;
  }

  if (call.name=="zonal_mean") {
    const auto bins = int_arg(*keyword(call,"bins"),"'bins'");
    EKAT_REQUIRE_MSG (bins>0,
        "Error! zonal_mean() needs a positive number of bins.\n"
        " - expression: " + ast::to_string(self) + "\n"
        " - bins: " + std::to_string(bins) + "\n");
    diag_name = "ZonalAvg";
    params.set<std::string>("number_of_zonal_bins",std::to_string(bins));
    return;
  }

  if (call.name=="shift") {
    // xarray's sign convention: a positive shift moves data forward, so
    // shift(time=1) is the value from one step BACK. A negative shift would be
    // the value from a step ahead, which a running model cannot know -- worth
    // saying out loud, since isel(lev=-1) makes -1 look like "one back".
    const auto n = int_arg(*keyword(call,"time"),"'time'");
    // TODO: support recursive shift (i.e., shift(time=2) would look back two steps)
    EKAT_REQUIRE_MSG (n==1,
        "Error! Only shift(time=1) is available.\n"
        " - expression: " + ast::to_string(self) + "\n"
        " - input: " + std::to_string(n) + "\n"
        " - a positive shift looks BACK in time, as in xarray, so time=1 is the\n"
        "   previous step. Negative would look ahead, which we cannot do, and\n"
        "   only one step of history is kept.\n");
    diag_name = "FieldPrev";
    return;
  }

  if (call.name=="searchsorted") {
    // Named after numpy/xarray's searchsorted: where a value falls in a sorted
    // coordinate. The receiver is the coordinate: p_mid/p_int for a pressure,
    // z_mid/z_int for a height above sea level, height_mid/height_int for a
    // height above the surface. This is what interp(..) depends on, so that
    // several fields interpolated to the same target share one search.
    std::string coord, layer;
    const auto us = operand.rfind('_');
    if (us!=std::string::npos) {
      coord = operand.substr(0,us);
      layer = operand.substr(us+1);
    }
    EKAT_REQUIRE_MSG ((coord=="p" or coord=="z" or coord=="height") and
                      (layer=="mid" or layer=="int"),
        "Error! searchsorted() needs a vertical coordinate as receiver.\n"
        " - expression: " + ast::to_string(self) + "\n"
        " - valid receivers: p_mid, p_int, z_mid, z_int, height_mid, height_int\n");
    const auto value = literal_str(*call.positional[0]);
    const auto* units = keyword(call,"units");
    diag_name = "VerticalLevelIndex";
    params.set<std::string>("vertical_layer",layer);
    params.set<std::string>("vertical_coordinate",coord);
    params.set<std::string>("value",value);
    params.set<std::string>("units",
        units==nullptr ? std::string(coord=="p" ? "Pa" : "m") : string_arg(*units,"'units'"));
    return;
  }

  if (call.name=="aerocom_weights") {
    // AeroCom cloud-top/bottom weights. A field is sampled at cloud top as
    // X.sum('lev',weights=cldfrac_tot.aerocom_weights('top')), so all fields
    // sampled at the same position and phase share one weights diag.
    const auto* phase = keyword(call,"phase");
    params.set<std::string>("position",string_arg(*call.positional[0],"the position"));
    params.set<std::string>("phase",
        phase==nullptr ? std::string("none") : string_arg(*phase,"'phase'"));
    EKAT_REQUIRE_MSG (operand=="cldfrac_tot",
        "Error! aerocom_weights() needs cldfrac_tot as receiver.\n"
        " - expression: " + ast::to_string(self) + "\n");
    diag_name = "AeroComWeights";
    return;
  }

  if (call.name=="over_dt") {
    // TODO: support dt as a constant, so T_mid/dt can work out of the box like p_mid/P0
    diag_name = "FieldOverDt";
    return;
  }

  if (call.name=="tend") {
    // Shorthand expanded here, not in the grammar. The operand is the
    // difference expression, which comes back through create_diagnostic().
    // NOTE: the inner parens around 'time=1' are how dexpr renders a keyword
    //       argument, so this matches what name_of() gives for the same
    //       expression written out by hand, and the two share one diag.
    diag_name = "FieldOverDt";
    params.set<std::string>("field_name",
        "(" + operand + "-" + operand + ".shift((time=1)))");
    return;
  }

  // validate_calls() rejects unknown names, so this means the registry and the
  // cases above have drifted apart.
  EKAT_ERROR_MSG (
      "Error! Internal error: '" + call.name + "' is registered but not translated.\n"
      " - expression: " + ast::to_string(self) + "\n");
}

} // anonymous namespace

std::shared_ptr<AbstractDiagnostic>
dexpr_create_diagnostic (const std::string& expr,
                         const std::shared_ptr<const AbstractGrid>& grid)
{
  ast::ExprPtr root;
  try {
    dexpr::parser::Parser parser {dexpr::Lexer{expr}};
    root = parser.parse();
  } catch (const dexpr::parser::ParserError& e) {
    EKAT_ERROR_MSG (
        "Error! '" + expr + "' is not a valid expression.\n" +
        std::string(e.what()));
  }

  // A bare identifier is a diag class name or a typo;
  // in that case, return nullptr to let the caller handle it.
  if (as<ast::Identifier>(*root)) {
    return nullptr;
  }

  dexpr::validate_calls(*root,eamxx_registry());

  std::string diag_name;
  ekat::ParameterList params(expr);
  params.set("grid_name",grid->name());

  if (Call call; as_call(*root,call)) {
    if (call.receiver==nullptr) {
      translate_function(call,*root,diag_name,params);
    } else {
      translate_method(call,*root,diag_name,params);
    }
  } else if (const auto* bin = as<ast::BinaryExpression>(*root)) {
    translate_binary(*bin,*root,diag_name,params);
  } else if (const auto* un = as<ast::UnaryExpression>(*root)) {
    translate_unary(*un,*root,diag_name,params);
  } else {
    unsupported("this is neither a diagnostic name nor an operation on a field",*root);
  }

  // Name the field after the request, so customers find what they asked for.
  params.set<std::string>("output_field_name",expr);
  // Mark how it resolved: an expression is not a usable NetCDF variable name,
  // so whoever writes it must require an output name.
  params.set<bool>("from_expression",true);

  return DiagnosticFactory::instance().create(diag_name,grid->get_comm(),params,grid);
}

} // namespace scream
