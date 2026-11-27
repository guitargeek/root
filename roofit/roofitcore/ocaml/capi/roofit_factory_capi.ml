(* The entry point of roofit_factory_stubs.c. This executable is linked as one
   object file with the OCaml runtime in it (-output-complete-obj), which
   RooFitCore links. *)

let () =
  (* Linking the threads library lets threads other than the one that started
     the runtime call into OCaml (caml_c_thread_register). *)
  ignore (Thread.self ());
  Callback.register "roofit_factory_lower" (fun expr prefix toplevel ->
      Roofit_factory.Plan.of_string ?prefix ~toplevel expr)
