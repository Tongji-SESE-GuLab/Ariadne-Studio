use anyhow::Result;
use ariadne_studio::{
    api::{self, Workspace},
    edit::Session,
    engine::Config,
    http::dispatch,
    protocol::Mcp,
    service::Studio,
};
use serde_json::{Value, json};
use std::fs;

fn sample() -> Result<(Studio, tempfile::TempDir)> {
    let dir = tempfile::tempdir()?;
    let app = Studio::new(
        Session::example()?,
        Config::default(),
        dir.path().to_path_buf(),
        true,
    )?;
    Ok((app, dir))
}
#[test]
fn failed_batch_restores_input_and_one_undo_on_commit() -> Result<()> {
    let (mut app, _dir) = sample()?;
    app.call("command", &json!({"line":"map diff 0.3"}))?;
    let before = app.call("state", &Value::Null)?;
    let first = app.session.grid.as_ref().unwrap().values[0];
    let p = json!({"lines":["sel CO","name CO Co7","macro tryme sel Co7","dist Co7 Nowhere"]});
    let result = app.call("batch", &p);
    assert!(result.is_err());
    assert_eq!(app.call("state", &Value::Null)?, before);
    assert_eq!(app.session.grid.as_ref().unwrap().values[0], first);
    let mut p = json!({"project":app.id,"revision":1,"dry_run":true,"label":"test edit","lines":["name CO Co7","sel Co7","dist Co7 N21"]});
    let answer = app.call("batch", &p)?;
    assert_eq!(answer["preview"]["selection"], json!(["Co7"]));
    assert_eq!(app.call("state", &Value::Null)?, before);
    p["dry_run"] = json!(false);
    let answer = app.call("batch", &p)?;
    assert!(
        (answer["result"]["payload"][2]["answer"]["payload"]["value"]
            .as_f64()
            .unwrap()
            - 1.9723)
            .abs()
            < 0.001
    );
    assert_eq!(answer["state"]["undo"], "test edit");
    assert_eq!(app.session.revision, 2);
    assert!(app.call("batch", &p).is_err());
    assert!(app.call("query", &json!({"line":"undo"})).is_err());
    assert!(
        app.call("batch", &json!({"lines":["isot","refine rust"]}))
            .is_err()
    );
    assert_eq!(app.session.revision, 2);
    app.call("command", &json!({"line":"undo"}))?;
    assert_eq!(app.session.state.model.atoms[0].label, "CO");
    Ok(())
}
#[test]
fn workspace_keeps_input_and_duplicate_outputs_intact() -> Result<()> {
    let (mut app, dir) = sample()?;
    let root = Workspace::new(dir.path())?;
    let p = json!({"path":"项目.ariadne","format":"ariadne"});
    root.execute(&mut app, "write", &p)?;
    assert!(root.execute(&mut app, "write", &p).is_err());
    assert!(
        root.execute(
            &mut app,
            "write",
            &json!({"path":"../bad.cif","format":"cif"})
        )
        .is_err()
    );
    let next = root.execute(&mut app, "read", &json!({"paths":["项目.ariadne"]}))?;
    assert_eq!(next["state"]["reflections"]["rows"], 11963);
    assert_eq!(app.parked.len(), 1);
    assert!(dispatch(&mut app, "read", br#"{"paths":["project.json"]}"#).is_err());
    assert!(fs::metadata(dir.path().join("项目.ariadne"))?.len() > 1000);
    Ok(())
}
#[test]
fn discover_http_operations_and_guarded_engine_request() -> Result<()> {
    let (mut app, _dir) = sample()?;
    let (_, data) = dispatch(&mut app, "schema", b"{}")?;
    let resp: Value = serde_json::from_slice(&data)?;
    let paths = resp["result"]["paths"].as_object().unwrap();
    assert_eq!(paths.len(), api::operations().len() + 2);
    for op in api::operations() {
        let o = &paths[&format!("/api/v1/{}", op.name)]["post"];
        assert_eq!(o["summary"], op.description);
        let e = app
            .call(op.name, &json!({"revision":app.session.revision+1}))
            .unwrap_err();
        assert!(e.to_string().contains("版本"), "{e}");
    }
    let (_, data) = dispatch(&mut app, "sites", br#"{"selector":"$N","size":2}"#)?;
    let v: Value = serde_json::from_slice(&data)?;
    assert_eq!(v["result"]["count"], 4);
    assert_eq!(v["result"]["rows"][0]["atom"]["el"], "N");
    let job = app.call(
        "run",
        &json!({"engine":"rust","action":"refine","options":{"cycles":3},"wait":true}),
    )?["result"]
        .clone();
    assert_eq!(job["status"], "succeeded", "{job}");
    let p = json!({"id":job["id"]});
    assert!(app.call("preview", &p).is_ok());
    app.call("command", &json!({"line":"name CO Co7"}))?;
    assert!(app.call("apply", &p).is_err());
    assert_eq!(app.session.state.model.atoms[0].label, "Co7");
    Ok(())
}
#[test]
fn mcp_handshake_discovery_tools_and_resources() -> Result<()> {
    let (mut app, dir) = sample()?;
    let root = Workspace::new(dir.path())?;
    let mut server = Mcp::default();
    let mut call = |method: &str, p: Value| {
        server
            .request(
                &mut app,
                Some(&root),
                &json!({"jsonrpc":"2.0","method":method,"params":p,"id":"r-7"}),
            )
            .unwrap()
    };
    assert!(call("tools/list", Value::Null)["error"].is_object());
    assert_eq!(
        call("initialize", json!({"protocolVersion":"2025-06-18"}))["result"]["protocolVersion"],
        "2025-06-18"
    );
    let list = call("tools/list", json!({}));
    assert!(
        list["result"]["tools"]
            .as_array()
            .unwrap()
            .iter()
            .any(|x| x["name"] == "studio_write")
    );
    let contact = call(
        "tools/call",
        json!({"name":"studio_query","arguments":{"line":"dist CO N21"}}),
    );
    let d = contact["result"]["structuredContent"]["result"]["payload"]["value"]
        .as_f64()
        .unwrap();
    assert!((d - 1.9723).abs() < 0.001);
    assert_eq!(
        call(
            "tools/call",
            json!({"name":"studio_query","arguments":{"line":"name CO Co7"}})
        )["result"]["isError"],
        true
    );
    assert_eq!(
        call("tools/call", json!({"name":"studio_query","arguments":{}}))["error"]["code"],
        -32602
    );
    let c = call(
        "resources/read",
        json!({"uri":"studio://project/model.cif"}),
    );
    assert!(
        c["result"]["contents"][0]["text"]
            .as_str()
            .unwrap()
            .contains("_atom_site_fract_x")
    );
    assert!(
        server
            .request(
                &mut app,
                None,
                &json!({"jsonrpc":"2.0","method":"notifications/initialized"})
            )
            .is_none()
    );
    Ok(())
}

#[test]
fn engine_parameters_accept_json_whitespace_and_literal_arrows() {
    let mut s = ariadne_studio::edit::Session::example().unwrap();
    let answer=s.command(r#"sel C11 >> engine rust autosolve { "algorithm": "hybrid", "names": ["C 1", "a \"sample\" >> b"], "trials": 17 }"#).unwrap();
    assert_eq!(answer.kind, "engine");
    assert_eq!(answer.payload["options"]["algorithm"], "hybrid");
    assert_eq!(answer.payload["options"]["names"][1], "a \"sample\" >> b");
    assert_eq!(answer.payload["options"]["trials"], 17);
    assert!(s.command("engine rust autosolve 5").is_err());
}

#[test]
fn listener_and_wait_targets_belong_to_one_document() -> Result<()> {
    let (mut s, _dir) = sample()?;
    let first = s.id.clone();
    let revision = s.session.revision;
    let listener = "SetOlex2RefinementListener()";
    let disable = "SetOlex2RefinementListener(off)";
    assert_eq!(s.client_command(listener)?.payload, true);
    s.call("batch", &json!({"lines":[disable],"dry_run":true}))?;
    assert_eq!(s.client_command(listener)?.payload, true);
    assert!(
        s.call("batch", &json!({"lines":[disable,"wait 2"]}))
            .is_err()
    );
    assert_eq!(s.client_command(listener)?.payload, true);
    s.client_command(disable)?;
    assert_eq!(s.client_command(listener)?.payload, false);
    assert_eq!(s.session.revision, revision);
    let j = s.call(
        "run",
        &json!({"engine":"rust","action":"refine","options":{"cycles":0},"wait":true}),
    )?;
    let id = j["result"]["id"].as_str().unwrap();
    assert_eq!(s.client_command("WaitFor refine")?.payload["id"], id);
    assert_eq!(
        s.client_command(&format!("waitfor {id}"))?.payload["id"],
        id
    );
    assert_eq!(s.client_command("wait -r 10")?.payload["ms"], 10);
    assert!(s.client_command("wait -1").is_err());
    s.new_document(Session::example()?)?;
    assert_eq!(s.client_command(listener)?.payload, true);
    assert!(s.client_command(&format!("waitfor {id}")).is_err());
    assert_eq!(s.client_command("waitfor process")?.kind, "message");
    assert_eq!(s.client_command("停止精修")?.kind, "message");
    s.call("switch", &json!({"id":first}))?;
    assert_eq!(s.client_command(listener)?.payload, false);
    assert_eq!(s.client_command("查看精修进度")?.payload, "jobs");
    Ok(())
}
