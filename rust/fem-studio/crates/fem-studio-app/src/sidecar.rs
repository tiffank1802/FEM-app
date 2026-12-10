//! Talking to the solver sidecar over HTTP.
//!
//! The contract is the one of the C++ workbench (`apps/fem_sidecar`):
//! `POST /api/studies` with a study document answers with its result document
//! (`backend`, `status`, optional `iterations`, `outputs`, optional `error`).
//! The request runs on a worker thread; the UI only polls the channel.

use fem_studio_core::StudyResult;
use std::time::Duration;

/// The sidecar endpoint of the workbench.
pub const SIDECAR_URL: &str = "http://127.0.0.1:8080/api/studies";

/// What came back from one POST.
#[derive(Clone, Debug)]
pub enum RunOutcome {
    /// The sidecar answered with a result document (its `status` may still
    /// be `failed`, with an `error`).
    Response(StudyResult),
    /// The sidecar answered, but not with a result document.
    HttpError { status: u16, body: String },
    /// No connection at all: the sidecar is not running (or not listening).
    Unreachable(String),
    /// A 2xx answer whose body is not a result document.
    BadResponse(String),
}

/// Interprets one HTTP answer. Pure, so the contract is unit-tested without
/// a server.
pub fn interpret_response(status: u16, body: &str) -> RunOutcome {
    if !(200..300).contains(&status) {
        return RunOutcome::HttpError {
            status,
            body: body.to_owned(),
        };
    }
    match StudyResult::from_json(body) {
        Ok(result) => RunOutcome::Response(result),
        Err(error) => RunOutcome::BadResponse(format!(
            "the sidecar answered {status} but the body is not a result document: {error}"
        )),
    }
}

/// POSTs a study document to the sidecar. Blocking: call from a worker thread.
pub fn post_study(study_json: &str) -> RunOutcome {
    post_study_to(SIDECAR_URL, study_json)
}

/// [`post_study`] against an explicit endpoint, so the HTTP contract can be
/// tested against a local probe server.
pub fn post_study_to(url: &str, study_json: &str) -> RunOutcome {
    let agent: ureq::Agent = ureq::Agent::config_builder()
        .timeout_global(Some(Duration::from_secs(120)))
        .http_status_as_error(false)
        .build()
        .into();

    let response = agent
        .post(url)
        .header("Content-Type", "application/json")
        .send(study_json);

    match response {
        Ok(mut response) => {
            let status = response.status().as_u16();
            match response.body_mut().read_to_string() {
                Ok(body) => interpret_response(status, &body),
                Err(error) => RunOutcome::Unreachable(format!(
                    "the sidecar answered {status} but its body could not be read: {error}"
                )),
            }
        }
        Err(ureq::Error::StatusCode(status)) => RunOutcome::HttpError {
            status,
            body: String::new(),
        },
        Err(error) => RunOutcome::Unreachable(error.to_string()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_result_document_is_accepted() {
        let outcome = interpret_response(
            200,
            r#"{"backend":"LinearElasticity<3>","status":"done","iterations":4,"outputs":["out.vtu"]}"#,
        );
        match outcome {
            RunOutcome::Response(result) => {
                assert_eq!(result.backend, "LinearElasticity<3>");
                assert_eq!(result.iterations, Some(4));
            }
            other => panic!("unexpected {other:?}"),
        }
    }

    #[test]
    fn a_failed_study_is_still_a_result() {
        let outcome = interpret_response(
            200,
            r#"{"backend":"x","status":"failed","outputs":[],"error":"mesh not found"}"#,
        );
        match outcome {
            RunOutcome::Response(result) => {
                assert!(!result.succeeded());
                assert_eq!(result.error.as_deref(), Some("mesh not found"));
            }
            other => panic!("unexpected {other:?}"),
        }
    }

    #[test]
    fn an_error_status_keeps_the_body() {
        match interpret_response(500, "backend exploded") {
            RunOutcome::HttpError { status, body } => {
                assert_eq!(status, 500);
                assert_eq!(body, "backend exploded");
            }
            other => panic!("unexpected {other:?}"),
        }
    }

    #[test]
    fn a_malformed_body_is_reported() {
        assert!(matches!(
            interpret_response(200, "not json"),
            RunOutcome::BadResponse(_)
        ));
    }

    /// One-shot HTTP probe: answers the request with `body` and returns what
    /// the client sent.
    fn probe_server(body: &'static str) -> (String, std::thread::JoinHandle<String>) {
        use std::io::{Read, Write};
        use std::net::TcpListener;

        let listener = TcpListener::bind("127.0.0.1:0").expect("bind the probe server");
        let address = listener.local_addr().expect("probe address");
        let handle = std::thread::spawn(move || {
            let (mut stream, _) = listener.accept().expect("accept one request");
            let mut request = Vec::new();
            let mut buffer = [0u8; 4096];
            loop {
                let read = stream.read(&mut buffer).expect("read the request");
                if read == 0 {
                    break;
                }
                request.extend_from_slice(&buffer[..read]);
                let text = String::from_utf8_lossy(&request);
                if let Some(headers_end) = text.find("\r\n\r\n") {
                    let content_length = text[..headers_end]
                        .lines()
                        .find_map(|line| {
                            let (name, value) = line.split_once(':')?;
                            name.eq_ignore_ascii_case("content-length")
                                .then(|| value.trim().parse::<usize>().ok())
                                .flatten()
                        })
                        .unwrap_or(0);
                    if request.len() >= headers_end + 4 + content_length {
                        break;
                    }
                }
            }
            write!(
                stream,
                "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
                body.len(),
                body
            )
            .expect("write the answer");
            stream.flush().expect("flush the answer");
            String::from_utf8_lossy(&request).into_owned()
        });
        (format!("http://{address}/api/studies"), handle)
    }

    #[test]
    fn posts_the_study_json_and_reads_the_result() {
        let (url, server) = probe_server(
            r#"{"backend":"Probe<3>","status":"done","iterations":2,"outputs":["probe.vtu"]}"#,
        );
        let outcome = post_study_to(&url, r#"{"module":"modal","mesh_path":"probe.msh"}"#);
        let request = server.join().expect("probe server");

        match outcome {
            RunOutcome::Response(result) => {
                assert_eq!(result.backend, "Probe<3>");
                assert_eq!(result.iterations, Some(2));
            }
            other => panic!("unexpected {other:?}"),
        }
        assert!(request.starts_with("POST /api/studies "), "{request}");
        assert!(request.contains("\"module\":\"modal\""), "{request}");
        assert!(
            request
                .to_ascii_lowercase()
                .contains("content-type: application/json"),
            "{request}"
        );
    }

    #[test]
    fn an_unreachable_sidecar_is_reported() {
        // Nothing listens on port 1: the connection is refused immediately.
        match post_study_to("http://127.0.0.1:1/api/studies", "{}") {
            RunOutcome::Unreachable(detail) => assert!(!detail.is_empty()),
            other => panic!("unexpected {other:?}"),
        }
    }
}
