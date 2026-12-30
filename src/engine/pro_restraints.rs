//! A local Pro job receives independent variables from the Pro optimizer.
//! At each physical model, Rust returns the same weighted residual vector
//! used in its own normal matrix. No listener or shared temporary file.
use crate::{
    crystal::*,
    native::{
        params::Point,
        restraint::{Layout, Restraints},
    },
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::io::{BufRead, BufReader, Read, Write};

pub(super) struct Bridge {
    pub layout: Layout,
    point: Point,
    evaluator: Restraints,
}
impl Bridge {
    pub fn new(m: &Model, notes: &mut Vec<String>) -> Result<Option<Self>> {
        let evaluator = Restraints::new(m, true, notes)?;
        let layout = evaluator.layout(m.atoms.len());
        if layout.rows == 0 {
            return Ok(None);
        }
        let point = Point::new(m, vec![1.]);
        ensure!(layout.rows <= 2_000_000, "限制残差过多，请缩小选区");
        notes.push(format!("Pro 每轮用 Rust 计算 {} 行限制残差", layout.rows));
        Ok(Some(Self {
            layout,
            point,
            evaluator,
        }))
    }
    pub fn description(
        &self,
        m: &Model,
        projection: &Value,
        notes: &mut Vec<String>,
    ) -> Result<Value> {
        let mut spec = json!(self.layout);
        let mut links = vec![];
        for &i in &self.layout.fvar {
            let group = projection["occupancies"]
                .as_array()
                .and_then(|groups| groups.iter().find(|g| g["number"] == i + 1));
            let motion = projection["motion"]["fvars"]
                .as_array()
                .and_then(|entries| entries.iter().find(|e| e["number"] == i + 1));
            if let Some(f) = motion {
                links.push(json!({"parameter":format!("FVAR{}",i+1),"column":f["column"]}));
            } else if let Some(g) = group {
                let term = &g["terms"][0];
                let index = m
                    .atoms
                    .iter()
                    .filter(|a| !a.is_q())
                    .position(|a| term["label"] == a.key())
                    .context("SUMP 占位参照无效")?;
                links.push(json!({"index":index,"slope":term["slope"],"offset":term["offset"]}));
            } else {
                notes.push(format!("SUMP 的 FVAR {} 使用输入的固定值", i + 1));
                links.push(json!({"fixed":self.point.fvar[i]}));
            }
        }
        spec["links"] = json!(links);
        spec["version"] = json!(1);
        Ok(spec)
    }
    fn update(&mut self, bytes: &[u8]) -> Result<Vec<f64>> {
        let p = &mut self.point;
        let mut values = bytes
            .chunks_exact(8)
            .map(|b| f64::from_le_bytes(b.try_into().unwrap()));
        for &i in &self.layout.xyz {
            p.positions[i] = V::from_fn(|_, _| values.next().unwrap());
            ensure!(p.positions[i].norm().is_finite(), "位点坐标无效")
        }
        for &i in &self.layout.adp {
            p.thermal[i] = tensor(std::array::from_fn(|_| values.next().unwrap()));
            ensure!(p.thermal[i].norm().is_finite(), "原子位移参数无效")
        }
        for &i in &self.layout.fvar {
            p.fvar[i] = finite(values.next().unwrap())?
        }
        let r = self.evaluator.eval(p);
        ensure!(
            r.len() == self.layout.rows && r.iter().all(|x| x.is_finite()),
            "限制残差数据无效"
        );
        Ok(r)
    }
}
pub(super) struct Channel {
    soft: Option<Bridge>,
    motion: Option<super::pro_motion::Motion>,
}
impl Channel {
    pub fn new(soft: Option<Bridge>, motion: Option<super::pro_motion::Motion>) -> Option<Self> {
        (soft.is_some() || motion.is_some()).then_some(Self { soft, motion })
    }
    pub fn run(mut self, input: impl Read, mut output: impl Write) -> Result<Value> {
        let mut reader = BufReader::new(input);
        let mut line = String::new();
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                bail!("Pro 在建立限制计算通道前退出")
            }
            if line.ends_with("AS1R\n") {
                break;
            }
        }
        let mut bytes = vec![];
        let mut reply = vec![];
        let mut initial = None::<Vec<f64>>;
        let mut calls = 0;
        loop {
            let mut header = [0];
            reader
                .read_exact(&mut header)
                .context("Pro 提前关闭限制计算通道")?;
            let code = header[0];
            if code == b'Q' {
                ensure!(self.soft.is_none(), "Pro 没有完成 SHELX 限制计算");
                return Ok(Value::Null);
            }
            let motion = matches!(code, b'P' | b'G');
            let r = if motion {
                let engine = self.motion.as_ref().context("未配置运动参数")?;
                bytes.resize(8 * engine.count(), 0);
                reader.read_exact(&mut bytes)?;
                let params = bytes
                    .chunks_exact(8)
                    .map(|x| f64::from_le_bytes(x.try_into().unwrap()))
                    .collect::<Vec<_>>();
                engine.evaluate(&params, code == b'G')?
            } else {
                ensure!(matches!(code, b'E' | b'F'), "未知的限制计算请求");
                let engine = self.soft.as_mut().context("未配置限制计算")?;
                let layout = &engine.layout;
                bytes.resize(
                    8 * (3 * layout.xyz.len() + 6 * layout.adp.len() + layout.fvar.len()),
                    0,
                );
                reader.read_exact(&mut bytes)?;
                engine.update(&bytes)?
            };
            reply.clear();
            for v in &r {
                reply.extend_from_slice(&v.to_le_bytes())
            }
            output.write_all(&reply)?;
            output.flush()?;
            if motion {
                continue;
            }
            if header[0] == b'F' {
                let mut summary = self
                    .soft
                    .as_ref()
                    .unwrap()
                    .evaluator
                    .report(&initial.context("Pro 尚未评估限制")?, &r)?;
                summary["evaluations"] = json!(calls);
                return Ok(summary);
            }
            calls += 1;
            if initial.is_none() {
                initial = Some(r)
            }
        }
    }
}
