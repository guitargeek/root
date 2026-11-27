(* Lowers factory expressions and prints the plans, and the reduced expression
   that RooFactoryWSTool would return for them if every object had been
   created. dune diffs the output with test_plan.expected. *)

open Roofit_factory

let cases =
  [
    (* creation of variables *)
    "x[-10,10]";
    "x[5]";
    "x[1,0,10]";
    "x[1,2,3,4]";
    "c[A,B=2,C]";
    "x[]";
    (* objects with given and automatic names *)
    "Gaussian::g(x[-10,10],m[0],s[3])";
    "Gaussian::g( x[-10, 10] ,\n m[0], s[3] )";
    "Gaussian(x[-10,10],m[0],s[1])";
    "Gaussian(x,Polynomial(y,{a0[1],a1[2]}),s[1])";
    "A::b::c(x)";
    "SUM:sum(a[0.5,0,1]*Gauss,Gauss)";
    "SUM::s(Gaussian:g(x,m,s),h)";
    "Foo::f()";
    (* operators and specials *)
    "SUM::model(f[0.5,0,1]*Gaussian::g1(x[-10,10],m1[0],s1[1]),Gaussian::g2(x,m2[2],s2[2]))";
    "SUM::s(f[0.5]*Gaussian(x,m,s),Exponential(x,c[-1]))";
    "SUM::s({Gaussian(x,m,s),Gaussian(x,m2,s)})";
    "PROD::p(Gaussian::g(x,m,s)|y,Exponential(y,c))";
    "SIMUL::sim(c[A,B],A=Gaussian(x,m,s),B=Exponential(x,c2[-1]))";
    "expr::f('x*y',x,y)";
    "EXPR::e(\"x*(y+z)\",x,y,z)";
    "int::I(f,x)";
    (* lists and composites at the top *)
    "{x[0,1],y[0,1],z}";
    "{}";
    "A=Gaussian::g(x,m,s)";
    "";
    (* meta arguments and aliases *)
    "$Alias(Gaussian,G)";
    "G::g(x,m,s)";
    "SIMCLONE::sc(model,$SplitParam(m,c))";
    (* errors *)
    "Gaussian::g[x,m,s]";
    "$Meta[x]";
    "Gaussian::g(x,m,s";
    "Gaussian::g(x,m,s))";
    "x[0,1)";
    "Foo::f(a)b";
    "expr::f('x*y,x,y)";
    "$Alias(a)";
    "{a,b}*c";
    "x[1,2]*";
    "*x";
    "a**b";
    "expr::f('x*y',x[0,1],y[2]*)";
    "(x)";
  ]

(* Runs a plan the way RooFactoryWSTool does, with fake objects: fresh names
   count up from gobj0, and creating something returns its instance name. *)
let simulate (plan : Plan.t) =
  let counter = ref 0 in
  let results = Array.make (Array.length plan.steps) "" in
  let render t =
    String.concat "" (List.map (function Plan.Text s -> s | Ref i -> results.(i)) t)
  in
  Array.iteri
    (fun i step ->
      results.(i) <-
        (match step with
        | Plan.Fresh_name ->
            incr counter;
            Printf.sprintf "gobj%d" (!counter - 1)
        | Alias _ -> ""
        | Real_var { name; _ } | Category { name; _ } -> name
        | Create { instance; _ } -> render instance))
    plan.steps;
  render plan.result

let () =
  List.iter
    (fun s ->
      Printf.printf "> %S\n" s;
      (match Plan.of_string ~toplevel:true s with
      | Error msg -> Printf.printf "error: %s\n" msg
      | Ok plan ->
          print_string (Plan.to_string plan);
          Printf.printf "reduced: %s\n" (simulate plan);
          (* printing the syntax tree gives back the input *)
          let s = Syntax.strip_whitespace s in
          let printed = Syntax.expr_to_string (Syntax.parse s) in
          if printed <> s then Printf.printf "printed differently: %s\n" printed);
      print_newline ())
    cases;
  (* RooFactoryWSTool passes the automatic name prefix around a special when
     the special processes expressions itself. *)
  match Plan.of_string ~prefix:"outer_2" ~toplevel:false "{Gaussian(x,m,s),y}" with
  | Ok plan -> print_string (Plan.to_string plan)
  | Error msg -> print_endline msg
