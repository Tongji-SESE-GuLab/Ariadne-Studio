use super::*;

/// Max-pivot Jacobi order for the sign of the Olex geometric variables.
/// Signed point-to-plane values need the same normal on both sides of a
/// finite-difference stencil. The reference normal locks that hemisphere.
pub(super) fn axis(points: &[V], plane: bool, reference: Option<V>) -> Result<(V, V)> {
    let (centre, mut n, _) = geometry::axes(points, plane)?;
    if !plane && points.len() == 2 {
        return Ok((centre, (points[1] - points[0]).normalize()));
    }
    if let Some(r) = reference {
        if n.dot(&r) < 0. {
            n = -n
        }
        return Ok((centre, n));
    }
    let mut g = points
        .iter()
        .map(|p| {
            let v = p - centre;
            v * v.transpose()
        })
        .sum::<M>()
        / points.len() as f64;
    let mut basis = M::identity();
    for _ in 0..40 {
        let mut best = (0, 1);
        for k in [(0, 2), (1, 2)] {
            if g[k].abs() > g[best].abs() {
                best = k
            }
        }
        let (i, j) = best;
        if g[best].abs() < 1e-15 {
            break;
        }
        let delta = g[(j, j)] - g[(i, i)];
        let angle = 0.5 * (2. * g[best] * if delta < 0. { -1. } else { 1. }).atan2(delta.abs());
        let (s, c) = angle.sin_cos();
        let mut r = M::identity();
        r[(i, i)] = c;
        r[(i, j)] = s;
        r[(j, i)] = -s;
        r[(j, j)] = c;
        g = r.transpose() * g * r;
        g[(i, j)] = 0.;
        g[(j, i)] = 0.;
        basis *= r;
    }
    let k = (basis.transpose() * n).iamax();
    let gap = (0..3)
        .filter(|&i| i != k)
        .map(|i| (g[(k, k)] - g[(i, i)]).abs())
        .fold(f64::INFINITY, f64::min);
    ensure!(gap > 1e-13, "没有唯一的拟合方向");
    if basis.column(k).dot(&n) < 0. {
        n = -n
    }
    Ok((centre, n))
}

#[derive(Clone)]
struct Location {
    centre: V,
    direction: Option<V>,
}
impl Location {
    fn vector(&self) -> Result<V> {
        self.direction.context("需指定直线、平面或法向")
    }
}
impl Variable {
    fn geometry(&self, points: &[V], directions: &[Option<V>]) -> Result<(f64, Vec<V>)> {
        let mut index = 0;
        let mut loc = Vec::new();
        for (j, o) in self.objects.iter().enumerate() {
            let end = index + o.sites.len();
            let sites = &points[index..end];
            let (c, n) = if matches!(o.kind.as_str(), "line" | "plane") {
                let (c, n) = axis(sites, o.kind == "plane", directions[j])?;
                (c, Some(n))
            } else {
                (geometry::centre(sites)?, None)
            };
            index = end;
            loc.push(Location {
                centre: c,
                direction: n,
            });
        }
        let centres = loc.iter().map(|q| q.centre).collect::<Vec<_>>();
        if self.kind == "angle" && loc.len() >= 3 {
            return Ok((geometry::measure(&centres)?.0, centres));
        }
        let [a, b] = [&self.objects[0], &self.objects[1]];
        let [x, y] = [&loc[0], &loc[1]];
        let [p, q] = [x.centre, y.centre];
        let delta = q - p;
        let centre_dist = || Ok((delta.norm(), vec![p, q]));
        match self.kind.as_str() {
            "angle" => {
                let u = x.vector()?;
                let mut v = y.vector()?;
                // Olex reports the interior angle for two bare planes.
                // Explicit normal references retain the oriented angle.
                if (a.kind == "plane" && a.property.is_empty())
                    || (b.kind == "plane" && b.property.is_empty())
                {
                    v = -v
                }
                let pivot = (p + q) / 2.;
                Ok((u.angle(&v).to_degrees(), vec![pivot + u, pivot, pivot + v]))
            }
            "height" => {
                let (base, point) = if a.kind == "plane" {
                    (x, q)
                } else {
                    ensure!(b.kind == "plane", "高度需要一个平面");
                    (y, p)
                };
                let u = base.vector()?;
                let h = (point - base.centre).dot(&u);
                Ok((h.abs(), vec![point, point - h * u]))
            }
            "distance"
                if (a.kind == "line" && a.property != "c")
                    || (b.kind == "line" && b.property != "c") =>
            {
                let (line, point) = if a.kind == "line" { (x, q) } else { (y, p) };
                let u = line.vector()?;
                let foot = line.centre + u.dot(&(point - line.centre)) * u;
                Ok(((point - foot).norm(), vec![point, foot]))
            }
            "distance" | "shift"
                if a.kind == "plane"
                    && b.kind == "plane"
                    && ((a.property == "c") != (b.property == "c")) =>
            {
                // CalculatedVars evaluates the first plane when it carries
                // the .c suffix and the second plane in the reverse order.
                let (base, target) = if a.property == "c" { (x, q) } else { (y, p) };
                let n = base.vector()?;
                let h = n.dot(&(target - base.centre));
                let foot = target - n * h;
                if self.kind == "shift" {
                    Ok(((foot - base.centre).norm(), vec![base.centre, foot]))
                } else {
                    Ok((h, vec![target, foot]))
                }
            }
            "shift" => {
                let (base, target) = if a.kind == "plane" {
                    (x, q)
                } else {
                    ensure!(b.kind == "plane", "横向偏移需要一个平面");
                    (y, p)
                };
                let n = base.vector()?;
                let foot = target - n.dot(&(target - base.centre)) * n;
                Ok(((foot - base.centre).norm(), vec![base.centre, foot]))
            }
            "distance" => centre_dist(),
            _ => bail!("未知的几何量"),
        }
    }
    pub(super) fn evaluate(&self, m: &Model, su: &GeometrySu) -> Result<Value> {
        self.validate()?;
        let pts = self
            .sites()
            .map(|r| r.point(m))
            .collect::<Result<Vec<_>>>()?;
        let positions = pts.iter().map(|q| m.cell.a * q.2).collect::<Vec<_>>();
        let mut offset = 0;
        let directions = self
            .objects
            .iter()
            .map(|o| {
                let end = offset + o.sites.len();
                let pos = &positions[offset..end];
                offset = end;
                if matches!(o.kind.as_str(), "line" | "plane") {
                    let use_normal = self.kind == "angle" || self.kind == "height";
                    Ok(Some(
                        axis(
                            pos,
                            o.kind == "plane",
                            if use_normal { o.normal } else { None },
                        )?
                        .1,
                    ))
                } else {
                    Ok(None)
                }
            })
            .collect::<Result<Vec<_>>>()?;
        let (x, path) = self.geometry(&positions, &directions)?;
        let angle = self.kind == "angle";
        let torsion = angle && self.objects.len() == 4;
        let unit = if angle { "°" } else { "Å" };
        let unstable = if angle {
            !torsion && x.to_radians().sin().abs() < 1e-8
        } else {
            x.abs() < 1e-9
        };
        let error = if unstable {
            None
        } else {
            su.scalar(&pts, torsion, |p| {
                self.geometry(p, &directions).ok().map(|t| t.0)
            })
        };
        let formatted = cif::with_su(x, error.unwrap_or(0.), if angle { 3 } else { 5 }, false);
        let refs = self
            .sites()
            .zip(&pts)
            .map(|(r, (i, _, _))| {
                let op = m.ops.iter().position(|o| o.eq_mod(&r.image)).unwrap();
                let shift: H = (r.image.t - m.ops[op].t).map(|v| v.round() as i32).into();
                json!({"site":i,"op":op,"shift":shift,"label":r.text(m)})
            })
            .collect::<Vec<_>>();
        Ok(
            json!({"name":self.name,"kind":if torsion{"torsion"}else{&self.kind},"publish":self.publish,
            "points":path,"sites":self.description(m),"references":refs,
            "value":x,"formatted":formatted,"unit":unit,"su":error,
            "uncertainty":if error.is_some(){crate::uncertainty::method(m)}else{"unavailable"},
            "objects":self.objects.iter().map(|o|o.desc()).collect::<Vec<_>>() }),
        )
    }
}
