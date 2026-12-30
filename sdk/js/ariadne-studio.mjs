/** HTTP client for Node 18+ or a same-origin Studio extension. */
export class Studio {
  #address
  #key
  constructor(launchURL) {
    const url = new URL(launchURL.trim())
    if (url.protocol !== 'http:' || !['127.0.0.1','localhost','[::1]'].includes(url.hostname)
        || !url.hash || url.username || url.search || url.pathname !== '/') {
      throw new Error('Expected a complete local Studio launch URL')
    }
    this.#address = url.origin + '/api/v1/'
    this.#key = url.hash.slice(1)
  }

  async request(method, params = {}, signal = undefined) {
    if (!/^[a-z-]+$/.test(method)) throw new Error('Invalid operation name')
    const binary = params instanceof Blob
    const response = await fetch(this.#address + method, {
      method: 'POST', signal, redirect: 'error',
      headers: {'X-Studio-Key': this.#key, 'Content-Type': binary ? 'application/octet-stream' : 'application/json'},
      body: binary ? params : JSON.stringify(params)
    })
    if (method === 'download' && response.ok) return new Uint8Array(await response.arrayBuffer())
    const r = await response.json()
    if (!r.ok) throw new Error(r.error || 'Request failed')
    return r
  }

  async call(method, params, signal) { return (await this.request(method, params, signal)).result }
  async guard() {
    const {project, revision} = await this.call('summary')
    return {project, revision}
  }
  async command(line, guard = {}) {
    const answer = await this.call('command', {...guard, line})
    if (answer.kind === 'wait') {
      const {ms, id} = answer.payload
      if (id) await this.wait(id)
      else if (ms != null) await new Promise(resolve => setTimeout(resolve, ms))
      else if (typeof requestAnimationFrame === 'function') {
        await new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)))
      }
    }
    return answer
  }
  async query(line, guard = {}) { return (await this.call('query', {...guard, line})).payload }
  async refinementHistory(guard = {}) {
    return this.call('refinement-history', guard)
  }

  async refinementResiduals(options = {}) {
    return this.call('refinement-residuals', options)
  }

  async refinementSummary({calculate = false, ...guard} = {}) {
    return this.call('refinement-summary', {...guard, calculate})
  }
  async updateParameters(file, {apply = false, xyzOnly = false, ...guard} = {}) {
    const {result} = await this.load([file], {
      ...guard, mode: apply ? 'update' : 'update-preview', options: xyzOnly ? ['-xyz'] : []
    })
    return apply ? result.payload : result
  }
  async script(source, params = {}) {
    return this.request('script', {dry_run:true, ...params, source})
  }
  async batch(lines, params = {}) { return this.request('batch', {...params, lines}) }
  async download(format, params = {}) { return this.request('download', {...params, format}) }
  async load(files, params = {}) {
    const chunks = Array.from(files, f => f instanceof Blob ? f : new Blob([f.bytes]))
    const description = {mode: 'open', ...params, files: chunks.map((c,i) => ({name:files[i].name, size:c.size}))}
    const json = new TextEncoder().encode(JSON.stringify(description))
    const size = new ArrayBuffer(4)
    new DataView(size).setUint32(0, json.byteLength, true)
    return this.request('upload', new Blob([size, json, ...chunks]))
  }
  async run(action, options = {}, params = {}) {
    const {onProgress, ...request} = params
    if (onProgress && request.wait === false) throw new Error('Pass onProgress to wait() when using wait=false')
    if (onProgress) request.wait = false
    const job = await this.call('run', {engine:'default', ...request, action, options})
    if (['failed','cancelled'].includes(job.status)) throw new Error(job.error || job.status)
    return onProgress ? this.wait(job.id, {onProgress}) : job
  }
  async progress(id, signal) { return this.call('job-progress', {id}, signal) }
  async wait(id, {timeout=1800000, interval=250, signal, onProgress} = {}) {
    const deadline = Date.now() + timeout
    const seen = new Set()
    for (;;) {
      const j = await this.progress(id, signal)
      if (j.status === 'succeeded') return this.call('job', {id}, signal)
      if (['failed','cancelled'].includes(j.status)) throw new Error(j.error || j.status)
      if (onProgress) for (const point of j.progress?.recent || []) {
        const key = [point.cycle, point.stage, point.step].join('/')
        if (seen.has(key)) continue
        seen.add(key)
        await onProgress(point)
      }
      if (Date.now() >= deadline) throw new Error('Timed out waiting for job ' + id)
      await new Promise(resolve => setTimeout(resolve, interval))
    }
  }
}
