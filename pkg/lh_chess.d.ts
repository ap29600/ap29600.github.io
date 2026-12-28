/* tslint:disable */
/* eslint-disable */

export function computer_move(position: string, player: string, evaluations_budget: number): Promise<string>;

export function game_status(position: string, player: string): string;

export function install_panic_hook(): void;

export function legal_moves(position: string, player: string): string;

export function new_game(): string;

export function play_move(position: string, mov: string): string;

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly computer_move: (a: number, b: number, c: number, d: number, e: number) => any;
    readonly game_status: (a: number, b: number, c: number, d: number) => [number, number];
    readonly install_panic_hook: () => void;
    readonly legal_moves: (a: number, b: number, c: number, d: number) => [number, number];
    readonly new_game: () => [number, number];
    readonly play_move: (a: number, b: number, c: number, d: number) => [number, number];
    readonly wasm_bindgen_df576075793498b7___convert__closures_____invoke___js_sys_5c79284289276c8a___Function_fn_wasm_bindgen_df576075793498b7___JsValue_____wasm_bindgen_df576075793498b7___sys__Undefined___js_sys_5c79284289276c8a___Function_fn_wasm_bindgen_df576075793498b7___JsValue_____wasm_bindgen_df576075793498b7___sys__Undefined_______true_: (a: number, b: number, c: any, d: any) => void;
    readonly wasm_bindgen_df576075793498b7___convert__closures_____invoke___wasm_bindgen_df576075793498b7___JsValue__core_d941ad8722425d2e___result__Result_____wasm_bindgen_df576075793498b7___JsError___true_: (a: number, b: number, c: any) => [number, number];
    readonly __wbindgen_exn_store: (a: number) => void;
    readonly __externref_table_alloc: () => number;
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_realloc: (a: number, b: number, c: number, d: number) => number;
    readonly __wbindgen_destroy_closure: (a: number, b: number) => void;
    readonly __externref_table_dealloc: (a: number) => void;
    readonly __wbindgen_start: () => void;
}

export type SyncInitInput = BufferSource | WebAssembly.Module;

/**
 * Instantiates the given `module`, which can either be bytes or
 * a precompiled `WebAssembly.Module`.
 *
 * @param {{ module: SyncInitInput }} module - Passing `SyncInitInput` directly is deprecated.
 *
 * @returns {InitOutput}
 */
export function initSync(module: { module: SyncInitInput } | SyncInitInput): InitOutput;

/**
 * If `module_or_path` is {RequestInfo} or {URL}, makes a request and
 * for everything else, calls `WebAssembly.instantiate` directly.
 *
 * @param {{ module_or_path: InitInput | Promise<InitInput> }} module_or_path - Passing `InitInput` directly is deprecated.
 *
 * @returns {Promise<InitOutput>}
 */
export default function __wbg_init (module_or_path?: { module_or_path: InitInput | Promise<InitInput> } | InitInput | Promise<InitInput>): Promise<InitOutput>;
