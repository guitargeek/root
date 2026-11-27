(* What RooFactoryWSTool has to do for one factory expression, in order.

   Lowering turns the syntax tree into a list of steps, children before their
   parents, and the reduced expression that RooFactoryWSTool::process() returns
   (e.g. "SUM::s(f[0.5]*Gaussian::g(x,m,s),h)" -> "s"). Running the steps needs
   the workspace and ROOT's reflection, so that stays in C++: whatever a step
   returns (the name of what it created) fills the holes that later templates
   have for it.

   The names of automatically named objects follow RooFactoryWSTool: an object
   in argument i of a call named "n" is named "n_i", item i of a list inside it
   "n_ij", and outside of any call a fresh "gobj<N>" that is not in the
   workspace yet (the Fresh_name step, which only C++ can answer). *)

type fragment = Text of string | Ref of int  (** the result of step i *)
type template = fragment list

(* roofit_factory_stubs.c reads these values directly: keep the order of the
   constructors and fields in sync with it. *)
type step =
  | Fresh_name
  | Alias of { alias : string; target : string }
  | Real_var of { name : string; values : string list }
  | Category of { name : string; states : string list }
  | Create of {
      cls : string;
      instance : template;
      args : template list;
      context : template option;
          (** the automatic name prefix around the call, for specials that
              process expressions themselves *)
    }

type t = { steps : step array; result : template }

let fail = Syntax.fail

let text s = if s = "" then [] else [ Text s ]

let rec merge_texts = function
  | Text a :: Text b :: rest -> merge_texts (Text (a ^ b) :: rest)
  | f :: rest -> f :: merge_texts rest
  | [] -> []

let join sep templates =
  List.concat (List.mapi (fun i t -> if i = 0 then t else Text sep :: t) templates)

(* RooFactoryWSTool::processCreateVar's test: a real variable if the first
   value looks like a number, a category otherwise. *)
let is_numeric s =
  s <> "" && match s.[0] with '0' .. '9' | '.' | '+' | '-' -> true | _ -> false

let lower ?prefix expr =
  let steps = Dynarray.create () in
  let emit step =
    Dynarray.add_last steps step;
    Dynarray.length steps - 1
  in
  (* RooFactoryWSTool::processExpression *)
  let rec process ~prefix (e : Syntax.expr) =
    (match e with
    | Composite (Meta { func = "$Alias"; args }, []) -> (
        match args with
        | [ target; alias ] ->
            let alias = Syntax.expr_to_string alias in
            ignore (emit (Alias { alias; target = Syntax.expr_to_string target }))
        | _ -> fail "$Alias() takes exactly two arguments, %d found" (List.length args))
    | _ -> ());
    match e with
    | List items ->
        let item i s =
          single ~prefix:(Option.map (fun p -> p @ text (string_of_int (i + 1))) prefix) s
        in
        (Text "{" :: join "," (List.mapi item items)) @ [ Text "}" ]
    | Composite (first, rest) ->
        (* Steps are emitted left to right, as RooFactoryWSTool creates the
           objects, so no evaluating both sides of an @ (right to left). *)
        let first = single ~prefix first in
        first @ List.concat_map (fun (sep, s) -> Text (String.make 1 sep) :: single ~prefix s) rest
  (* RooFactoryWSTool::processSingleExpression *)
  and single ~prefix (s : Syntax.single) =
    match s with
    | Empty -> []
    | Literal s | Atom s -> [ Text s ]
    | Var { name; values } ->
        let step =
          match values with
          | first :: _ when is_numeric first ->
              let n = List.length values in
              if n > 3 then fail "%s takes 1 to 3 numbers, %d found" name n;
              Real_var { name; values }
          | _ -> Category { name; states = values }
        in
        ignore (emit step);
        [ Text name ]
    | Call { cls; name; args } ->
        let automatic () =
          match prefix with Some prefix -> prefix | None -> [ Ref (emit Fresh_name) ]
        in
        let cls, instance =
          match (name, Syntax.colon_pieces cls) with
          | Some name, _ -> (cls, [ Text name ])
          (* "SUM:sum(...)": RooFactoryWSTool makes the automatic name
             "SUM:sum::gobj0" (using up a number), and then splits it at every
             ':' into the class SUM and the name sum. *)
          | None, cls :: name :: _ ->
              ignore (automatic ());
              (cls, [ Text name ])
          | None, pieces -> ((match pieces with c :: _ -> c | [] -> cls), automatic ())
        in
        let arg i a = merge_texts (process ~prefix:(Some (instance @ text (Printf.sprintf "_%d" (i + 1)))) a) in
        let args = List.mapi arg args in
        let context = Option.map merge_texts prefix in
        [ Ref (emit (Create { cls; instance = merge_texts instance; args; context })) ]
    | Meta { func; args } ->
        (Text (func ^ "(") :: join "," (List.map (process ~prefix) args)) @ [ Text ")" ]
  in
  let result = process ~prefix:(Option.map text prefix) expr in
  { steps = Dynarray.to_array steps; result = merge_texts result }

(* The entry point for RooFactoryWSTool. [toplevel] is set for
   RooFactoryWSTool::process(), which also removes whitespace, and unset for
   processExpression(), which gets reduced expressions back from C++. *)
let of_string ?prefix ~toplevel s =
  let s = if toplevel then Syntax.strip_whitespace s else s in
  match lower ?prefix (Syntax.parse s) with
  | plan -> Ok plan
  | exception Syntax.Error msg -> Error msg

let template_to_string t =
  String.concat ""
    (List.map (function Text s -> s | Ref i -> Printf.sprintf "<%d>" i) t)

let step_to_string = function
  | Fresh_name -> "fresh-name"
  | Alias { alias; target } -> Printf.sprintf "alias %s -> %s" alias target
  | Real_var { name; values } -> Printf.sprintf "real %s[%s]" name (String.concat "," values)
  | Category { name; states } -> Printf.sprintf "category %s[%s]" name (String.concat "," states)
  | Create { cls; instance; args; context } ->
      Printf.sprintf "create %s::%s(%s)%s" cls (template_to_string instance)
        (String.concat ", " (List.map template_to_string args))
        (match context with
        | Some c -> " in " ^ template_to_string c
        | None -> "")

let to_string plan =
  let lines =
    Array.to_list (Array.mapi (fun i s -> Printf.sprintf "%3d %s" i (step_to_string s)) plan.steps)
  in
  String.concat "\n" (lines @ [ "    result " ^ template_to_string plan.result ]) ^ "\n"
