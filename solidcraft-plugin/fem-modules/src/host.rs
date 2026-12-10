//! Hand-written bindings for the `craft:plugin@0.2.0` component world.
//!
//! The bindings are written by hand because this offline build has no
//! `wit-bindgen` generator (only the runtime crate is cached) and no
//! `wasm32-unknown-unknown` standard library to install. They implement the
//! canonical ABI exactly as the WIT in `wit/plugin.wit` declares it:
//!
//! - `string` parameters flatten to `(pointer, length)` pairs of `i32`;
//! - a `result` whose flattened form does not fit in one value is returned
//!   indirectly: an import takes an extra return-area pointer, an export
//!   returns the pointer to an area it allocated with `cabi_realloc`;
//! - the return area is a one-byte discriminant, three bytes of padding, then
//!   the payload at offset 4 (both `string` and `plugin-error` align to 4);
//! - `result<string, plugin-error>` is 24 bytes, as is
//!   `result<_, plugin-error>`.
//!
//! The host validates the resulting component against the vendored WIT, so a
//! mistake here is reported by `solidcraft-cli plugin check` rather than
//! silently accepted.

use alloc::format;
use alloc::string::String;
use alloc::vec::Vec;
use core::alloc::{GlobalAlloc, Layout};
use core::ptr;

/// Bytes in a return area for `result<_, plugin-error>` or
/// `result<string, plugin-error>`: 4 bytes of discriminant and padding plus
/// the 20-byte `plugin-error` payload (two strings at most).
const RETURN_AREA_BYTES: usize = 24;
/// Offset of a variant payload: the discriminant is one byte, the payload
/// aligns to 4.
const PAYLOAD_OFFSET: usize = 4;

// ---------------------------------------------------------------------------
// Allocator
// ---------------------------------------------------------------------------

/// A bump allocator over the module's linear memory.
///
/// One plugin invocation is short-lived and the host gives each invocation a
/// fresh instance, so memory is never returned; `cabi_realloc` and the study
/// strings simply move the pointer forward.
struct BumpAllocator;

/// Next free byte. Zero until the first allocation, then at least `__heap_base`.
static mut NEXT_FREE: usize = 0;

extern "C" {
    /// Defined by the wasm linker: the first byte past the stack and static data.
    static __heap_base: u8;
}

const WASM_PAGE: usize = 65536;

unsafe impl GlobalAlloc for BumpAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if NEXT_FREE == 0 {
            NEXT_FREE = &__heap_base as *const u8 as usize;
        }
        let start = (NEXT_FREE + layout.align() - 1) & !(layout.align() - 1);
        let end = start + layout.size();
        let have = core::arch::wasm32::memory_size(0) * WASM_PAGE;
        if end > have {
            let pages = (end - have + WASM_PAGE - 1) / WASM_PAGE;
            if core::arch::wasm32::memory_grow(0, pages) == usize::MAX {
                return ptr::null_mut();
            }
        }
        NEXT_FREE = end;
        start as *mut u8
    }

    unsafe fn dealloc(&self, _ptr: *mut u8, _layout: Layout) {}
}

#[global_allocator]
static ALLOCATOR: BumpAllocator = BumpAllocator;

/// The canonical ABI allocator the host calls to place arguments in guest memory.
///
/// # Safety
/// Called by the host with the canonical ABI's `realloc` contract.
#[no_mangle]
pub unsafe extern "C" fn cabi_realloc(
    old_ptr: *mut u8,
    old_len: usize,
    align: usize,
    new_len: usize,
) -> *mut u8 {
    if new_len == 0 {
        // The canonical ABI asks for a dangling, aligned pointer, never null.
        return align as *mut u8;
    }
    let layout = Layout::from_size_align_unchecked(new_len, align);
    let new_ptr = ALLOCATOR.alloc(layout);
    if new_ptr.is_null() {
        return new_ptr;
    }
    if old_len != 0 {
        ptr::copy_nonoverlapping(old_ptr, new_ptr, old_len.min(new_len));
    }
    new_ptr
}

// ---------------------------------------------------------------------------
// Strings and return areas
// ---------------------------------------------------------------------------

/// Copy a UTF-8 string the host placed in guest memory.
fn read_string(pointer: *const u8, length: usize) -> String {
    let bytes = unsafe { core::slice::from_raw_parts(pointer, length) };
    String::from_utf8_lossy(bytes).into_owned()
}

fn read_u32(bytes: &[u8], offset: usize) -> u32 {
    u32::from_le_bytes([
        bytes[offset],
        bytes[offset + 1],
        bytes[offset + 2],
        bytes[offset + 3],
    ])
}

/// Read a `string` from a return area or payload at `offset`.
fn string_at(bytes: &[u8], offset: usize) -> String {
    let pointer = read_u32(bytes, offset) as *const u8;
    let length = read_u32(bytes, offset + 4) as usize;
    read_string(pointer, length)
}

fn write_u32(bytes: &mut [u8], offset: usize, value: u32) {
    bytes[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
}

/// Hand a `String` to the host by leaking its buffer; the instance ends after
/// the call, so the host reads it before anything could free it.
pub fn leak_string(text: String) -> (u32, u32) {
    let mut bytes = text.into_bytes();
    let pointer = bytes.as_mut_ptr() as u32;
    let length = bytes.len() as u32;
    core::mem::forget(bytes);
    (pointer, length)
}

/// Copy `bytes` into a fresh guest allocation aligned to `align` and return
/// its address. The host reads lists and strings through such pointers; the
/// bump allocator never reuses memory, so the copy outlives the call.
pub fn allocate_bytes(bytes: &[u8], align: usize) -> u32 {
    unsafe {
        let layout = Layout::from_size_align_unchecked(bytes.len().max(1), align);
        let area = ALLOCATOR.alloc(layout);
        if !bytes.is_empty() {
            ptr::copy_nonoverlapping(bytes.as_ptr(), area, bytes.len());
        }
        area as u32
    }
}

/// Allocate a zeroed return area of `RETURN_AREA_BYTES`.
fn allocate_return_area() -> *mut u8 {
    unsafe {
        let layout = Layout::from_size_align_unchecked(RETURN_AREA_BYTES, 4);
        let area = ALLOCATOR.alloc(layout);
        ptr::write_bytes(area, 0, RETURN_AREA_BYTES);
        area
    }
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

/// The `plugin-error` variant, mirrored so the plugin can build one.
pub enum PluginError {
    PermissionDenied(String),
    CommandFailed { command: String, reason: String },
    LimitExceeded(String),
    InvalidManifest { field: String, reason: String },
    InvalidInput { field: String, reason: String },
    Trap(String),
    Cancelled,
    Unsupported(String),
}

impl PluginError {
    pub fn invalid_input(field: &str, reason: impl Into<String>) -> Self {
        Self::InvalidInput {
            field: String::from(field),
            reason: reason.into(),
        }
    }

    fn case(&self) -> u8 {
        match self {
            Self::PermissionDenied(_) => 0,
            Self::CommandFailed { .. } => 1,
            Self::LimitExceeded(_) => 2,
            Self::InvalidManifest { .. } => 3,
            Self::InvalidInput { .. } => 4,
            Self::Trap(_) => 5,
            Self::Cancelled => 6,
            Self::Unsupported(_) => 7,
        }
    }
}

impl core::fmt::Display for PluginError {
    fn fmt(&self, formatter: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::PermissionDenied(text) => write!(formatter, "permission denied: {text}"),
            Self::CommandFailed { command, reason } => {
                write!(formatter, "command {command} failed: {reason}")
            }
            Self::LimitExceeded(text) => write!(formatter, "limit exceeded: {text}"),
            Self::InvalidManifest { field, reason } => {
                write!(formatter, "invalid manifest {field}: {reason}")
            }
            Self::InvalidInput { field, reason } => {
                write!(formatter, "invalid input {field}: {reason}")
            }
            Self::Trap(text) => write!(formatter, "trap: {text}"),
            Self::Cancelled => formatter.write_str("cancelled"),
            Self::Unsupported(text) => write!(formatter, "unsupported: {text}"),
        }
    }
}

/// Decode the `plugin-error` stored at `bytes[offset..]`.
fn plugin_error_at(bytes: &[u8], offset: usize) -> PluginError {
    let payload = offset + PAYLOAD_OFFSET;
    match bytes[offset] {
        0 => PluginError::PermissionDenied(string_at(bytes, payload)),
        1 => PluginError::CommandFailed {
            command: string_at(bytes, payload),
            reason: string_at(bytes, payload + 8),
        },
        2 => PluginError::LimitExceeded(string_at(bytes, payload)),
        3 => PluginError::InvalidManifest {
            field: string_at(bytes, payload),
            reason: string_at(bytes, payload + 8),
        },
        4 => PluginError::InvalidInput {
            field: string_at(bytes, payload),
            reason: string_at(bytes, payload + 8),
        },
        5 => PluginError::Trap(string_at(bytes, payload)),
        6 => PluginError::Cancelled,
        7 => PluginError::Unsupported(string_at(bytes, payload)),
        other => PluginError::Trap(format!("unknown plugin-error case {other}")),
    }
}

// ---------------------------------------------------------------------------
// Imports
// ---------------------------------------------------------------------------

#[link(wasm_import_module = "craft:plugin/commands@0.2.0")]
extern "C" {
    #[link_name = "run"]
    fn host_run(
        command: *const u8,
        command_len: usize,
        args: *const u8,
        args_len: usize,
        return_area: *mut u8,
    );
}

#[link(wasm_import_module = "craft:plugin/files@0.2.0")]
extern "C" {
    #[link_name = "read-file"]
    fn host_read_file(
        grant: *const u8,
        grant_len: usize,
        path: *const u8,
        path_len: usize,
        return_area: *mut u8,
    );
    #[link_name = "write-file"]
    fn host_write_file(
        grant: *const u8,
        grant_len: usize,
        path: *const u8,
        path_len: usize,
        data: *const u8,
        data_len: usize,
        return_area: *mut u8,
    );
}

#[link(wasm_import_module = "craft:plugin/log@0.2.0")]
extern "C" {
    #[link_name = "log"]
    fn host_log(level: u8, message: *const u8, message_len: usize);
}

#[link(wasm_import_module = "craft:plugin/control@0.2.0")]
extern "C" {
    #[link_name = "progress"]
    fn host_progress(fraction: f32, message: *const u8, message_len: usize);
    #[link_name = "cancelled"]
    fn host_cancelled() -> u32;
}

#[link(wasm_import_module = "craft:plugin/ui@0.2.0")]
extern "C" {
    #[link_name = "set-data"]
    fn host_set_data(
        panel: *const u8,
        panel_len: usize,
        updates: *const u8,
        updates_len: usize,
        return_area: *mut u8,
    );
    #[link_name = "clear-data"]
    fn host_clear_data(panel: *const u8, panel_len: usize, return_area: *mut u8);
}

/// Read a `result<string, plugin-error>` the host wrote into `area`.
fn take_string_result(area: &[u8]) -> Result<String, PluginError> {
    match area[0] {
        0 => Ok(string_at(area, PAYLOAD_OFFSET)),
        1 => Err(plugin_error_at(area, PAYLOAD_OFFSET)),
        other => Err(PluginError::Trap(format!(
            "bad result discriminant {other}"
        ))),
    }
}

/// Read a `result<_, plugin-error>` the host wrote into `area`.
fn take_unit_result(area: &[u8]) -> Result<(), PluginError> {
    match area[0] {
        0 => Ok(()),
        1 => Err(plugin_error_at(area, PAYLOAD_OFFSET)),
        other => Err(PluginError::Trap(format!(
            "bad result discriminant {other}"
        ))),
    }
}

/// Read a `result<list<u8>, plugin-error>` the host wrote into `area`: the
/// payload at `PAYLOAD_OFFSET` is the list's pointer and length, or the error.
fn take_list_result(area: &[u8]) -> Result<Vec<u8>, PluginError> {
    match area[0] {
        0 => {
            let pointer = read_u32(area, PAYLOAD_OFFSET) as *const u8;
            let length = read_u32(area, PAYLOAD_OFFSET + 4) as usize;
            let bytes = unsafe { core::slice::from_raw_parts(pointer, length) };
            Ok(bytes.to_vec())
        }
        1 => Err(plugin_error_at(area, PAYLOAD_OFFSET)),
        other => Err(PluginError::Trap(format!(
            "bad result discriminant {other}"
        ))),
    }
}

/// Call one app command through `craft:plugin/commands.run`.
pub fn commands_run(command: &str, args: &str) -> Result<String, PluginError> {
    let mut area = [0u8; RETURN_AREA_BYTES];
    unsafe {
        host_run(
            command.as_ptr(),
            command.len(),
            args.as_ptr(),
            args.len(),
            area.as_mut_ptr(),
        );
    }
    take_string_result(&area)
}

/// Write one file through `craft:plugin/files.write-file`.
pub fn files_write_file(grant: &str, path: &str, data: &[u8]) -> Result<(), PluginError> {
    let mut area = [0u8; RETURN_AREA_BYTES];
    unsafe {
        host_write_file(
            grant.as_ptr(),
            grant.len(),
            path.as_ptr(),
            path.len(),
            data.as_ptr(),
            data.len(),
            area.as_mut_ptr(),
        );
    }
    take_unit_result(&area)
}

/// Read one file through `craft:plugin/files.read-file`.
///
/// A path inside the grant with no file there is the `invalid-input` error
/// (field `path`, reason `no such file`), not a permission failure: the caller
/// decides whether that is an empty state or an error.
pub fn files_read_file(grant: &str, path: &str) -> Result<Vec<u8>, PluginError> {
    let mut area = [0u8; RETURN_AREA_BYTES];
    unsafe {
        host_read_file(
            grant.as_ptr(),
            grant.len(),
            path.as_ptr(),
            path.len(),
            area.as_mut_ptr(),
        );
    }
    take_list_result(&area)
}

// ---------------------------------------------------------------------------
// Panel data
// ---------------------------------------------------------------------------

/// Size of `datum`: a path string (8) plus the `value` variant (16, aligned to
/// the 8-byte payload of its number and integer cases).
const DATUM_BYTES: usize = 24;
/// `value` case indexes, in the interface's declaration order.
const VALUE_NUMBER: u8 = 3;
const VALUE_TEXT: u8 = 4;

/// The scalar a datum holds; only the cases a panel of this plugin shows.
pub enum UiValue {
    Text(String),
    Number(f64),
}

/// One entry in a panel's data, addressed by a slash path such as "/tools/3/dia".
pub struct Datum {
    pub path: String,
    pub value: UiValue,
}

impl Datum {
    pub fn text(path: impl Into<String>, text: impl Into<String>) -> Self {
        Self { path: path.into(), value: UiValue::Text(text.into()) }
    }

    pub fn number(path: impl Into<String>, number: f64) -> Self {
        Self { path: path.into(), value: UiValue::Number(number) }
    }
}

/// Replace some of a panel's data through `craft:plugin/ui.set-data`.
///
/// The `datum` list is a pointer and an element count; each datum is the leak
/// of its path string, then the value variant: a case byte, padding to 8, and
/// the payload (a string pair, or a little-endian f64).
pub fn ui_set_data(panel: &str, updates: &[Datum]) -> Result<(), PluginError> {
    let mut elements = Vec::with_capacity(updates.len() * DATUM_BYTES);
    for datum in updates {
        let (path_pointer, path_length) = leak_string(datum.path.clone());
        elements.extend_from_slice(&path_pointer.to_le_bytes());
        elements.extend_from_slice(&path_length.to_le_bytes());
        let (case, payload) = match &datum.value {
            UiValue::Text(text) => {
                let (pointer, length) = leak_string(text.clone());
                let mut payload = [0u8; 8];
                payload[..4].copy_from_slice(&pointer.to_le_bytes());
                payload[4..].copy_from_slice(&length.to_le_bytes());
                (VALUE_TEXT, payload)
            }
            UiValue::Number(number) => (VALUE_NUMBER, number.to_le_bytes()),
        };
        elements.push(case);
        elements.extend_from_slice(&[0u8; 7]);
        elements.extend_from_slice(&payload);
    }
    debug_assert_eq!(elements.len(), updates.len() * DATUM_BYTES);
    // `datum` aligns to 8 (its value may be an f64 or s64), and a Vec<u8> only
    // guarantees 1: copy into an allocation with the list's own alignment.
    let elements = allocate_bytes(&elements, 8);
    let mut area = [0u8; RETURN_AREA_BYTES];
    unsafe {
        host_set_data(
            panel.as_ptr(),
            panel.len(),
            elements as *const u8,
            updates.len(),
            area.as_mut_ptr(),
        );
    }
    take_unit_result(&area)
}

/// Empty a panel's data through `craft:plugin/ui.clear-data`.
///
/// `set-data` merges: a path it does not mention keeps its old value. A panel
/// that shows a variable list (the result outputs) clears first so rows of an
/// earlier read do not stay behind.
pub fn ui_clear_data(panel: &str) -> Result<(), PluginError> {
    let mut area = [0u8; RETURN_AREA_BYTES];
    unsafe {
        host_clear_data(panel.as_ptr(), panel.len(), area.as_mut_ptr());
    }
    take_unit_result(&area)
}
/// Log one message; the level is the WIT `log.level` enum (debug, info, warn, error).
pub fn log(level: u8, message: &str) {
    unsafe { host_log(level, message.as_ptr(), message.len()) }
}

/// Report progress to the host's operations list.
pub fn progress(fraction: f32, message: &str) {
    unsafe { host_progress(fraction, message.as_ptr(), message.len()) }
}

/// Whether the user asked to stop this run.
pub fn cancelled() -> bool {
    unsafe { host_cancelled() != 0 }
}

// ---------------------------------------------------------------------------
// Export
// ---------------------------------------------------------------------------

/// Write the `plugin-error` payload of `error` at the payload offset.
fn write_error_payload(bytes: &mut [u8], error: PluginError) {
    bytes[PAYLOAD_OFFSET] = error.case();
    match error {
        PluginError::PermissionDenied(text)
        | PluginError::LimitExceeded(text)
        | PluginError::Trap(text)
        | PluginError::Unsupported(text) => {
            let (pointer, length) = leak_string(text);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET, pointer);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET + 4, length);
        }
        PluginError::CommandFailed { command, reason } => {
            let (command_ptr, command_len) = leak_string(command);
            let (reason_ptr, reason_len) = leak_string(reason);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET, command_ptr);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET + 4, command_len);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET + 8, reason_ptr);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET + 12, reason_len);
        }
        PluginError::InvalidManifest { field, reason }
        | PluginError::InvalidInput { field, reason } => {
            let (field_ptr, field_len) = leak_string(field);
            let (reason_ptr, reason_len) = leak_string(reason);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET, field_ptr);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET + 4, field_len);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET + 8, reason_ptr);
            write_u32(bytes, PAYLOAD_OFFSET + PAYLOAD_OFFSET + 12, reason_len);
        }
        PluginError::Cancelled => {}
    }
}

/// Store `result` in a fresh return area and hand it to the host.
pub fn finish(result: Result<String, PluginError>) -> *mut u8 {
    let area = allocate_return_area();
    unsafe {
        match result {
            Ok(text) => {
                let (pointer, length) = leak_string(text);
                let bytes = core::slice::from_raw_parts_mut(area, RETURN_AREA_BYTES);
                write_u32(bytes, PAYLOAD_OFFSET, pointer);
                write_u32(bytes, PAYLOAD_OFFSET + 4, length);
            }
            Err(error) => {
                let bytes = core::slice::from_raw_parts_mut(area, RETURN_AREA_BYTES);
                bytes[0] = 1;
                write_error_payload(bytes, error);
            }
        }
    }
    area
}

/// Store `result<_, plugin-error>` in a fresh return area.
pub fn finish_unit(result: Result<(), PluginError>) -> *mut u8 {
    let area = allocate_return_area();
    if let Err(error) = result {
        let bytes = unsafe { core::slice::from_raw_parts_mut(area, RETURN_AREA_BYTES) };
        bytes[0] = 1;
        write_error_payload(bytes, error);
    }
    area
}

/// Copy an exported argument string.
pub fn exported_string(pointer: *const u8, length: usize) -> String {
    read_string(pointer, length)
}
