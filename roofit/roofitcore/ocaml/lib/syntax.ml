(* Syntax of the RooWorkspace::factory() language.

   This is what RooFactoryWSTool's string scanning accepts, once all
   whitespace is removed from the input:

     expr   ::= '{' single {',' single} '}'             a list
              | single {sep single}                     sep is '=', '|' or '*'
     single ::= (nothing)
              | quote ... quote                         a string literal, kept as is
              | atom                                    a name or a number
              | name '[' value {',' value} ']'          x[-10,10], c[A,B=2]
              | cls '::' name '(' expr {',' expr} ')'   an object with a given name
              | cls '(' expr {',' expr} ')'             an object named automatically
              | '$' meta '(' expr {',' expr} ')'        a meta argument, e.g. $Alias()

   An atom is anything without '(' and '['. As in RooFactoryWSTool, list items
   are singles, not exprs, and the values of a variable stay raw strings.

   Where the C++ scanner silently produced garbage (trailing characters after a
   closing bracket, mismatched bracket kinds, a separator with nothing on one
   side), this parser raises [Error].

   One quirk is kept, because ROOT's own tests rely on it: RooFactoryWSTool
   splits "cls::name" with strtok() at every ':', taking the first two
   pieces. So "A::b::c(...)" is "A::b(...)", and "SUM:sum(...)", which has no
   "::" and is therefore named automatically, still gets the name "sum" (see
   Plan.lower). *)

exception Error of string

let fail fmt = Printf.ksprintf (fun msg -> raise (Error msg)) fmt

type expr =
  | List of single list
  | Composite of single * (char * single) list

and single =
  | Empty
  | Literal of string
  | Atom of string
  | Var of { name : string; values : string list }
  | Call of { cls : string; name : string option; args : expr list }
  | Meta of { func : string; args : expr list }

let is_quote c = c = '\'' || c = '"'

let closing = function
  | '(' -> ')'
  | '[' -> ']'
  | '{' -> '}'
  | c -> invalid_arg (Printf.sprintf "closing %c" c)

(* Index just after the string literal that starts at [i]. *)
let skip_literal s i =
  match String.index_from_opt s (i + 1) s.[i] with
  | Some j -> j + 1
  | None -> fail "unterminated string literal in %s" s

(* Index just after the bracket that closes the one at [i]. Brackets in string
   literals don't count. *)
let skip_brackets s i =
  let rec go i expected =
    match expected with
    | [] -> i
    | close :: outer -> (
        if i >= String.length s then fail "missing '%c' in %s" close s;
        match s.[i] with
        | ('(' | '[' | '{') as c -> go (i + 1) (closing c :: expected)
        | (')' | ']' | '}') as c ->
            if c <> close then fail "'%c' where '%c' was expected in %s" c close s;
            go (i + 1) outer
        | c when is_quote c -> go (skip_literal s i) expected
        | _ -> go (i + 1) expected)
  in
  go (i + 1) [ closing s.[i] ]

(* Splits [s] at the characters for which [is_sep] holds, outside of brackets
   and string literals: "a*b|c" -> ("a", [('*', "b"); ('|', "c")]). *)
let split_top is_sep s =
  let n = String.length s in
  (* [pieces] has the finished pieces in reverse, each with the separator
     that ends it. *)
  let rec go start i pieces =
    if i >= n then (pieces, String.sub s start (n - start))
    else
      match s.[i] with
      | '(' | '[' | '{' -> go start (skip_brackets s i) pieces
      | (')' | ']' | '}') as c -> fail "unexpected '%c' in %s" c s
      | c when is_quote c -> go start (skip_literal s i) pieces
      | c when is_sep c ->
          go (i + 1) (i + 1) ((String.sub s start (i - start), c) :: pieces)
      | _ -> go start (i + 1) pieces
  in
  let pieces, last = go 0 0 [] in
  (* Move each separator from the end of its piece to the start of the next. *)
  let first, rest =
    List.fold_left
      (fun (next, rest) (piece, sep) -> (piece, (sep, next) :: rest))
      (last, []) pieces
  in
  (first, rest)

(* An empty string is one empty item, as in RooFactoryWSTool. *)
let split_commas s =
  let first, rest = split_top (Char.equal ',') s in
  first :: List.map snd rest

let index_of_bracket s =
  let rec go i =
    if i >= String.length s then None
    else match s.[i] with '(' | '[' -> Some i | _ -> go (i + 1)
  in
  go 0

(* The pieces of [s] between colons, as strtok(s, ":") gives them. *)
let colon_pieces s = List.filter (fun p -> p <> "") (String.split_on_char ':' s)

let contains_double_colon s =
  let rec go i = i + 1 < String.length s && ((s.[i] = ':' && s.[i + 1] = ':') || go (i + 1)) in
  go 0

(* "Cls::name" -> Some ("Cls", "name"), the first two pieces between colons. *)
let split_class head =
  if not (contains_double_colon head) then None
  else
    match colon_pieces head with
    | cls :: name :: _ -> Some (cls, name)
    | _ -> fail "expected Class::Instance, got %s" head

let rec parse_expr s =
  if s <> "" && s.[0] = '{' then begin
    let j = skip_brackets s 0 in
    if j <> String.length s then fail "unexpected characters after the list %s" s;
    List (List.map parse_single (split_commas (String.sub s 1 (j - 2))))
  end
  else
    let first, rest = split_top (function '=' | '|' | '*' -> true | _ -> false) s in
    (* RooFactoryWSTool ignored a missing side ("x[1,2]*" made x) *)
    if rest <> [] && List.mem "" (first :: List.map snd rest) then
      fail "'=', '|' and '*' need something on both sides in %s" s;
    Composite (parse_single first, List.map (fun (sep, p) -> (sep, parse_single p)) rest)

and parse_single s =
  if s = "" then Empty
  else if is_quote s.[0] then begin
    if skip_literal s 0 <> String.length s then
      fail "unexpected characters after the string literal in %s" s;
    Literal s
  end
  else
    match index_of_bracket s with
    | None -> Atom s
    | Some i -> (
        let bracket = s.[i] in
        let head = String.sub s 0 i in
        let j = skip_brackets s i in
        if j <> String.length s then
          fail "unexpected characters after '%c' in %s" (closing bracket) s;
        if head = "" then fail "missing name before '%c' in %s" bracket s;
        let args = split_commas (String.sub s (i + 1) (j - i - 2)) in
        match (bracket, split_class head) with
        | '(', Some (cls, name) ->
            Call { cls; name = Some name; args = List.map parse_expr args }
        | _, Some _ -> fail "Class::Instance must be followed by (...) in %s" s
        | '(', None when head.[0] = '$' ->
            Meta { func = head; args = List.map parse_expr args }
        | _, None when head.[0] = '$' ->
            fail "$MetaClass must be followed by (...) in %s" s
        | '(', None -> Call { cls = head; name = None; args = List.map parse_expr args }
        | _, None -> Var { name = head; values = args })

let is_space = function ' ' | '\t' | '\n' | '\011' | '\012' | '\r' -> true | _ -> false

(* RooWorkspace::factory() ignores all whitespace, even in string literals. *)
let strip_whitespace s =
  let b = Buffer.create (String.length s) in
  String.iter (fun c -> if not (is_space c) then Buffer.add_char b c) s;
  Buffer.contents b

let parse s = parse_expr s

let rec expr_to_string = function
  | List items -> "{" ^ String.concat "," (List.map single_to_string items) ^ "}"
  | Composite (first, rest) ->
      String.concat ""
        (single_to_string first
        :: List.map (fun (sep, s) -> String.make 1 sep ^ single_to_string s) rest)

and single_to_string = function
  | Empty -> ""
  | Literal s | Atom s -> s
  | Var { name; values } -> name ^ "[" ^ String.concat "," values ^ "]"
  | Call { cls; name; args } ->
      let name = match name with Some n -> "::" ^ n | None -> "" in
      cls ^ name ^ "(" ^ String.concat "," (List.map expr_to_string args) ^ ")"
  | Meta { func; args } -> func ^ "(" ^ String.concat "," (List.map expr_to_string args) ^ ")"
