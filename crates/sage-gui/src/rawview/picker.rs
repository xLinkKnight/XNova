//! The Windows folder picker for the raw-data viewer's page.
//!
//! A web page cannot hand XNova a folder's path, so the page asks XNova's
//! server, which shows the picker. sage-gui is not the foreground program then
//! (the browser is), and Windows would open a new window behind the browser;
//! so on Windows the picker is owned by a hidden topmost window, which keeps
//! it in front.

use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};

/// One picker at a time
static OPEN: AtomicBool = AtomicBool::new(false);

/// Pick a folder (`None`: cancelled, or a picker is already open)
pub fn pick_folder(title: &str) -> Result<Option<PathBuf>, String> {
    if OPEN.swap(true, Ordering::SeqCst) {
        return Err("a folder picker is already open (it may be behind another window)".into());
    }
    let picked = pick(title);
    OPEN.store(false, Ordering::SeqCst);
    Ok(picked)
}

#[cfg(not(windows))]
fn pick(title: &str) -> Option<PathBuf> {
    rfd::FileDialog::new().set_title(title).pick_folder()
}

#[cfg(windows)]
fn pick(title: &str) -> Option<PathBuf> {
    use raw_window_handle::{
        DisplayHandle, HandleError, HasDisplayHandle, HasWindowHandle, RawWindowHandle, Win32WindowHandle, WindowHandle,
    };
    use std::num::NonZeroIsize;
    use windows::core::w;
    use windows::Win32::Foundation::HWND;
    use windows::Win32::UI::WindowsAndMessaging::{
        CreateWindowExW, DestroyWindow, GetSystemMetrics, SetForegroundWindow, SM_CXSCREEN, SM_CYSCREEN, WS_EX_TOOLWINDOW,
        WS_EX_TOPMOST, WS_POPUP,
    };

    struct Owner(HWND);
    impl HasWindowHandle for Owner {
        fn window_handle(&self) -> Result<WindowHandle<'_>, HandleError> {
            let handle = Win32WindowHandle::new(NonZeroIsize::new(self.0 .0 as isize).ok_or(HandleError::Unavailable)?);
            // the window lives until the picker closes (below)
            Ok(unsafe { WindowHandle::borrow_raw(RawWindowHandle::Win32(handle)) })
        }
    }
    impl HasDisplayHandle for Owner {
        fn display_handle(&self) -> Result<DisplayHandle<'_>, HandleError> {
            Ok(DisplayHandle::windows())
        }
    }

    let owner = unsafe {
        let (cx, cy) = (GetSystemMetrics(SM_CXSCREEN), GetSystemMetrics(SM_CYSCREEN));
        CreateWindowExW(
            WS_EX_TOPMOST | WS_EX_TOOLWINDOW,
            w!("STATIC"),
            w!("XNova"),
            WS_POPUP,
            cx / 2 - 300,
            cy / 4,
            1,
            1,
            None,
            None,
            None,
            None,
        )
    };
    match owner {
        Ok(hwnd) => {
            unsafe {
                let _ = SetForegroundWindow(hwnd);
            }
            let picked = rfd::FileDialog::new().set_title(title).set_parent(&Owner(hwnd)).pick_folder();
            unsafe {
                let _ = DestroyWindow(hwnd);
            }
            picked
        }
        Err(_) => rfd::FileDialog::new().set_title(title).pick_folder(),
    }
}
