/* Surface-tangent polarization sticks. The same camera equations as main.html. */
(() => {
    "use strict";
    class PolarizationOverlay {
        constructor(canvas, notify) {
            this.canvas = canvas;
            this.ctx = canvas.getContext("2d");
            this.notify = notify;
            this.enabled = false;
            this.key = null;
            this.rows = null;
            this.cache = new Map();
            this.request = 0;
            canvas.hidden = true;
        }
        setEnabled(enabled) {
            this.enabled = enabled;
            this.canvas.hidden = !enabled;
            if (enabled) this.load();
            else { ++this.request; this.notify(""); }
        }
        setMap(key) {
            if (this.key === key) return;
            this.key = key;
            this.rows = null;
            ++this.request;
            if (this.enabled) this.load();
        }
        async load() {
            if (!this.key) return;
            const request = ++this.request;
            const key = this.key;
            this.notify("偏光線を読み込み中…");
            try {
                if (!this.cache.has(key)) {
                    const response = await fetch(`./textures/polarization/${key}.json?v=1`);
                    if (!response.ok) throw new Error(`HTTP ${response.status}`);
                    const data = await response.json();
                    if (!Array.isArray(data.segments) || !data.segments.every(row =>
                        Array.isArray(row) && row.length === 6 && row.every(Number.isFinite))) {
                        throw new Error("Invalid polarization directions");
                    }
                    this.cache.set(key, data.segments);
                }
                if (request !== this.request || !this.enabled) return;
                this.rows = this.cache.get(key);
                this.notify("短線＝偏光の向き · 長さは一定" + (key === "cmb" ? " · 信頼マスク適用" : ""));
            } catch (error) {
                if (request !== this.request || !this.enabled) return;
                this.rows = null;
                this.notify("偏光線を読み込めませんでした。OFF→ONで再試行できます。");
                console.error(error);
            }
        }
        static project(point, longitude, latitude, distance, width, height, verticalOffset = 0.16, skyTanHalfFov = 0, basis = null) {
            if (basis) {
                // Columns of skyBasis are screen left, up and forward in Galactic coordinates.
                const dot = i => basis[i]*point[0] + basis[i+1]*point[1] + basis[i+2]*point[2];
                const depth = dot(6);
                if (depth <= 0.0001) return null;
                const scale = height / (2 * skyTanHalfFov * depth);
                return [width/2 - dot(0)*scale, height/2 - dot(3)*scale];
            }
            const cl = Math.cos(longitude), sl = Math.sin(longitude);
            const ca = Math.cos(latitude), sa = Math.sin(latitude);
            const x = cl*point[0] - sl*point[2];
            const z1 = sl*point[0] + cl*point[2];
            const y = ca*point[1] - sa*z1;
            const z = sa*point[1] + ca*z1;
            if (skyTanHalfFov > 0) {
                // Inverse of the inside sky ray in the WebGL shader.
                if (z <= 0.0001) return null;
                const scale = height / (2 * skyTanHalfFov * z);
                return [width/2 - x*scale, height/2 - y*scale];
            }
            if (distance*z <= 1) return null; // Occluded by the sphere.
            const scale = height / (2*0.42*(distance-z));
            return [width/2 + x*scale, height*(0.5-verticalOffset/2) - y*scale];
        }
        draw(longitude, latitude, distance, width, height, pixelRatio, ready, verticalOffset = 0.16, skyTanHalfFov = 0, basis = null) {
            if (!this.enabled) return;
            const canvas = this.canvas, ctx = this.ctx;
            if (canvas.width !== width || canvas.height !== height) {
                canvas.width = width; canvas.height = height;
            }
            ctx.clearRect(0,0,width,height);
            if (!ready || !this.rows) return;
            ctx.beginPath();
            // Two-degree segments, sampled as short great-circle arcs.
            const angles = [-Math.PI/180, 0, Math.PI/180];
            for (const row of this.rows) {
                const points = angles.map(a => {
                    const c = Math.cos(a), s = Math.sin(a);
                    return PolarizationOverlay.project([
                        c*row[0]+s*row[3], c*row[1]+s*row[4], c*row[2]+s*row[5]
                    ],longitude,latitude,distance,width,height,verticalOffset,skyTanHalfFov,basis);
                });
                if (points.some(p => !p)) continue;
                ctx.moveTo(...points[0]);
                ctx.lineTo(...points[1]);
                ctx.lineTo(...points[2]);
            }
            ctx.lineCap = "round";
            ctx.strokeStyle = "rgba(255,255,255,0.65)";
            ctx.lineWidth = 2.8*pixelRatio;
            ctx.stroke();
            ctx.strokeStyle = "rgba(12,20,32,0.92)";
            ctx.lineWidth = 1.25*pixelRatio;
            ctx.stroke();
        }
    }
    globalThis.PolarizationOverlay = PolarizationOverlay;
})();
