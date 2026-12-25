// Phone axes -> local east/north/up -> equatorial -> Galactic sky.
// All sensor and location data are transient and local to this page.
(() => {
    "use strict";
    const rad = Math.PI / 180;
    const { sin, cos, atan2, hypot } = Math;
    const compassPoints = ["北", "北東", "東", "南東", "南", "南西", "西", "北西"];

    // NOAA WMM2025, 2025.0 to 2030.0. Columns n,m,g,h,dg/dt,dh/dt.
    // https://www.ncei.noaa.gov/products/world-magnetic-model/wmm-coefficients
    const coefficients = [[1.0,0.0,-29351.8,0.0,12.0,0.0],
        [1.0,1.0,-1410.8,4545.4,9.7,-21.5],
        [2.0,0.0,-2556.6,0.0,-11.6,0.0],
        [2.0,1.0,2951.1,-3133.6,-5.2,-27.7],
        [2.0,2.0,1649.3,-815.1,-8.0,-12.1],
        [3.0,0.0,1361.0,0.0,-1.3,0.0],
        [3.0,1.0,-2404.1,-56.6,-4.2,4.0],
        [3.0,2.0,1243.8,237.5,0.4,-0.3],
        [3.0,3.0,453.6,-549.5,-15.6,-4.1],
        [4.0,0.0,895.0,0.0,-1.6,0.0],
        [4.0,1.0,799.5,278.6,-2.4,-1.1],
        [4.0,2.0,55.7,-133.9,-6.0,4.1],
        [4.0,3.0,-281.1,212.0,5.6,1.6],
        [4.0,4.0,12.1,-375.6,-7.0,-4.4],
        [5.0,0.0,-233.2,0.0,0.6,0.0],
        [5.0,1.0,368.9,45.4,1.4,-0.5],
        [5.0,2.0,187.2,220.2,0.0,2.2],
        [5.0,3.0,-138.7,-122.9,0.6,0.4],
        [5.0,4.0,-142.0,43.0,2.2,1.7],
        [5.0,5.0,20.9,106.1,0.9,1.9],
        [6.0,0.0,64.4,0.0,-0.2,0.0],
        [6.0,1.0,63.8,-18.4,-0.4,0.3],
        [6.0,2.0,76.9,16.8,0.9,-1.6],
        [6.0,3.0,-115.7,48.8,1.2,-0.4],
        [6.0,4.0,-40.9,-59.8,-0.9,0.9],
        [6.0,5.0,14.9,10.9,0.3,0.7],
        [6.0,6.0,-60.7,72.7,0.9,0.9],
        [7.0,0.0,79.5,0.0,-0.0,0.0],
        [7.0,1.0,-77.0,-48.9,-0.1,0.6],
        [7.0,2.0,-8.8,-14.4,-0.1,0.5],
        [7.0,3.0,59.3,-1.0,0.5,-0.8],
        [7.0,4.0,15.8,23.4,-0.1,0.0],
        [7.0,5.0,2.5,-7.4,-0.8,-1.0],
        [7.0,6.0,-11.1,-25.1,-0.8,0.6],
        [7.0,7.0,14.2,-2.3,0.8,-0.2],
        [8.0,0.0,23.2,0.0,-0.1,0.0],
        [8.0,1.0,10.8,7.1,0.2,-0.2],
        [8.0,2.0,-17.5,-12.6,0.0,0.5],
        [8.0,3.0,2.0,11.4,0.5,-0.4],
        [8.0,4.0,-21.7,-9.7,-0.1,0.4],
        [8.0,5.0,16.9,12.7,0.3,-0.5],
        [8.0,6.0,15.0,0.7,0.2,-0.6],
        [8.0,7.0,-16.8,-5.2,-0.0,0.3],
        [8.0,8.0,0.9,3.9,0.2,0.2],
        [9.0,0.0,4.6,0.0,-0.0,0.0],
        [9.0,1.0,7.8,-24.8,-0.1,-0.3],
        [9.0,2.0,3.0,12.2,0.1,0.3],
        [9.0,3.0,-0.2,8.3,0.3,-0.3],
        [9.0,4.0,-2.5,-3.3,-0.3,0.3],
        [9.0,5.0,-13.1,-5.2,0.0,0.2],
        [9.0,6.0,2.4,7.2,0.3,-0.1],
        [9.0,7.0,8.6,-0.6,-0.1,-0.2],
        [9.0,8.0,-8.7,0.8,0.1,0.4],
        [9.0,9.0,-12.9,10.0,-0.1,0.1],
        [10.0,0.0,-1.3,0.0,0.1,0.0],
        [10.0,1.0,-6.4,3.3,0.0,0.0],
        [10.0,2.0,0.2,0.0,0.1,-0.0],
        [10.0,3.0,2.0,2.4,0.1,-0.2],
        [10.0,4.0,-1.0,5.3,-0.0,0.1],
        [10.0,5.0,-0.6,-9.1,-0.3,-0.1],
        [10.0,6.0,-0.9,0.4,0.0,0.1],
        [10.0,7.0,1.5,-4.2,-0.1,0.0],
        [10.0,8.0,0.9,-3.8,-0.1,-0.1],
        [10.0,9.0,-2.7,0.9,-0.0,0.2],
        [10.0,10.0,-3.9,-9.1,-0.0,-0.0],
        [11.0,0.0,2.9,0.0,0.0,0.0],
        [11.0,1.0,-1.5,0.0,-0.0,-0.0],
        [11.0,2.0,-2.5,2.9,0.0,0.1],
        [11.0,3.0,2.4,-0.6,0.0,-0.0],
        [11.0,4.0,-0.6,0.2,0.0,0.1],
        [11.0,5.0,-0.1,0.5,-0.1,-0.0],
        [11.0,6.0,-0.6,-0.3,0.0,-0.0],
        [11.0,7.0,-0.1,-1.2,-0.0,0.1],
        [11.0,8.0,1.1,-1.7,-0.1,-0.0],
        [11.0,9.0,-1.0,-2.9,-0.1,0.0],
        [11.0,10.0,-0.2,-1.8,-0.1,0.0],
        [11.0,11.0,2.6,-2.3,-0.1,0.0],
        [12.0,0.0,-2.0,0.0,0.0,0.0],
        [12.0,1.0,-0.2,-1.3,0.0,-0.0],
        [12.0,2.0,0.3,0.7,-0.0,0.0],
        [12.0,3.0,1.2,1.0,-0.0,-0.1],
        [12.0,4.0,-1.3,-1.4,-0.0,0.1],
        [12.0,5.0,0.6,-0.0,-0.0,-0.0],
        [12.0,6.0,0.6,0.6,0.1,-0.0],
        [12.0,7.0,0.5,-0.1,-0.0,-0.0],
        [12.0,8.0,-0.1,0.8,0.0,0.0],
        [12.0,9.0,-0.4,0.1,0.0,-0.0],
        [12.0,10.0,-0.2,-1.0,-0.1,-0.0],
        [12.0,11.0,-1.3,0.1,-0.0,0.0],
        [12.0,12.0,-0.7,0.2,-0.1,-0.1]];

    function declination(lat, lon, year, heightKm = 0) {
        // Geodetic WGS84 to geocentric latitude and radius.
        const phi = lat * rad, lambda = lon * rad;
        const e2 = 0.00669437999014;
        const N = 6378.137 / Math.sqrt(1 - e2 * sin(phi)**2);
        const x = (N + heightKm) * cos(phi);
        const z = (N * (1 - e2) + heightKm) * sin(phi);
        const geocentric = atan2(z, x);
        const theta = Math.max(1e-7, Math.min(Math.PI - 1e-7, Math.PI/2 - geocentric));
        const c = cos(theta), s = sin(theta), ratio = 6371.2 / hypot(x, z);
        const P = Array.from({length:13}, () => new Float64Array(13));
        const D = P.map(row => row.slice());
        P[0][0] = 1;
        let north = 0, east = 0, outward = 0;
        for (const [n,m,g0,h0,dg,dh] of coefficients) {
            // Schmidt semi-normalized associated Legendre functions and d/dtheta.
            if (n === m) {
                const k = n === 1 ? 1 : Math.sqrt((2*n-1)/(2*n));
                P[n][m] = k * s * P[n-1][m-1];
                D[n][m] = k * (c * P[n-1][m-1] + s * D[n-1][m-1]);
            } else {
                const a = (2*n-1) / Math.sqrt(n*n-m*m);
                const b = Math.sqrt(((n-1)**2-m*m)/(n*n-m*m));
                P[n][m] = a*c*P[n-1][m] - b*(P[n-2]?.[m] ?? 0);
                D[n][m] = a*(c*D[n-1][m]-s*P[n-1][m]) - b*(D[n-2]?.[m] ?? 0);
            }
            const g = g0 + (year-2025)*dg, h = h0 + (year-2025)*dh;
            const a = ratio**(n+2);
            const field = a*(g*cos(m*lambda) + h*sin(m*lambda));
            north += field * D[n][m];
            east += a*m*(g*sin(m*lambda) - h*cos(m*lambda))*P[n][m]/s;
            outward += (n+1)*field*P[n][m];
        }
        const angle = phi-geocentric;
        return atan2(east, north*cos(angle) - outward*sin(angle));
    }

    function rotateZ([x,y,z], a) { return [x*cos(a)-y*sin(a), x*sin(a)+y*cos(a), z]; }
    function rotateY([x,y,z], a) { return [x*cos(a)+z*sin(a), y, z*cos(a)-x*sin(a)]; }
    function rotateX([x,y,z], a) { return [x, y*cos(a)-z*sin(a), y*sin(a)+z*cos(a)]; }

    // Intrinsic Z-X'-Y'' angles, measured in the natural orientation of the device.
    // https://www.w3.org/TR/orientation-event/#worked-example
    function deviceFrame(alpha, beta, gamma, screenAngle) {
        const rotate = v => rotateZ(rotateX(rotateY(rotateZ(v, -screenAngle), gamma), beta), alpha);
        return [rotate([1,0,0]), rotate([0,1,0]), rotate([0,0,-1])];
    }

    function toGalactic(latitude, longitude, time) {
        const d = time / 86400000 - 10957.5; // days since J2000.0, UTC ~ UT1
        const t = d / 36525;
        const lst = (280.46061837 + 360.98564736629*d + 0.000387933*t*t + longitude) * rad;
        const a = latitude*rad;
        // Invert precession of the mean equator of date to J2000 (IAU 1976).
        const zeta = (2306.2181 + 0.30188*t + 0.017998*t*t)*t*rad/3600;
        const z = (2306.2181 + 1.09468*t + 0.018203*t*t)*t*rad/3600;
        const theta = (2004.3109 - 0.42665*t - 0.041833*t*t)*t*rad/3600;
        return ([east,north,up]) => {
            const meridian = [up*cos(a)-north*sin(a), east, up*sin(a)+north*cos(a)];
            const [X,Y,Z] = rotateZ(rotateY(rotateZ(meridian,lst-z),theta),-zeta);
            // ICRS -> Galactic, permuted to the globe's (l=90, north, l=0) axes.
            return [
                0.4941094279*X - 0.4448296300*Y + 0.7469822445*Z,
               -0.8676661490*X - 0.1980763734*Y + 0.4559837762*Z,
               -0.0548755604*X - 0.8734370902*Y - 0.4838350155*Z
            ];
        };
    }

    function skyMatrix(frame, transform) {
        const [right, up, forward] = frame.map(transform);
        // The sky shader's horizontal camera coordinate increases to screen left.
        return new Float32Array([...right.map(x => -x), ...up, ...forward]);
    }

    // The local tangent plane cuts the perspective image in a straight line.
    function horizon(ctx, frame, width, height, tanHalf, pixelRatio) {
        const [right, up, forward] = frame;
        const w = width/pixelRatio, h = height/pixelRatio, f = h/(2*tanHalf);
        ctx.setTransform(pixelRatio,0,0,pixelRatio,0,0);
        ctx.clearRect(0,0,w,h);
        const a = right[2], b = -up[2], c = forward[2]*f;
        const level = ([x,y]) => a*(x-w/2) + b*(y-h/2) + c;
        const corners = [[0,0],[w,0],[w,h],[0,h]];
        const crossings = [], ground = [];
        for (let i=0; i<4; ++i) {
            const p = corners[i], q = corners[(i+1)%4];
            const s = level(p), t = level(q);
            if (s < 0) ground.push(p);
            if ((s < 0) !== (t < 0)) {
                const point = p.map((v,k) => v+(q[k]-v)*s/(s-t));
                ground.push(point);
                crossings.push(point);
            }
        }
        if (ground.length) {
            ctx.beginPath();
            ground.forEach(p => ctx.lineTo(...p));
            ctx.closePath();
            ctx.fillStyle = "rgba(4,15,35,.30)";
            ctx.fill();
        }
        if (crossings.length !== 2) return;
        const [start,end] = crossings;
        ctx.beginPath();
        ctx.moveTo(...start);
        ctx.lineTo(...end);
        ctx.strokeStyle = "#061427de";
        ctx.lineWidth = 4;
        ctx.stroke();
        ctx.strokeStyle = "#b0fff3";
        ctx.lineWidth = 2;
        ctx.stroke();
        ctx.font = "bold 13px system-ui, sans-serif";
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        function badge(x,y,text) {
            ctx.fillStyle = "#061427ed";
            const half = ctx.measureText(text).width/2 + 7;
            ctx.fillRect(x-half,y-11,2*half,22);
            ctx.fillStyle = "#b0fff3";
            ctx.fillText(text,x,y);
        }
        const marks = [];
        for (let i=0; i<8; i++) {
            const angle = i*Math.PI/4;
            const dot = v => v[0]*sin(angle) + v[1]*cos(angle);
            const depth = dot(forward);
            if (depth <= 0) continue;
            const x = w/2 + f*dot(right)/depth, y = h/2 - f*dot(up)/depth;
            if (x<24 || x>w-24 || y<12 || y>h-12) continue;
            badge(x,y,compassPoints[i]);
            marks.push([x,y]);
        }
        for (const t of [.72,.28,.5]) {
            const x = start[0]+t*(end[0]-start[0]), y = start[1]+t*(end[1]-start[1]);
            if (x<32 || x>w-32 || y<12 || y>h-12 || marks.some(p=>hypot(x-p[0],y-p[1])<58)) continue;
            badge(x,y,"地平線");
            break;
        }
    }

    class SkyTracker {
        constructor(canvas, notify) {
            this.canvas = canvas;
            this.ctx = canvas.getContext("2d");
            this.notify = notify;
            this.serial = 0;
            this.active = false;
            this.onOrientation = this.onOrientation.bind(this);
        }
        stop(message = "") {
            ++this.serial;
            this.active = false;
            this.location = this.angles = this.matrix = this.offset = null;
            this.lastLabel = null;
            this.calibrating = false;
            this.canvas.hidden = true;
            clearTimeout(this.timeout);
            window.removeEventListener("deviceorientationabsolute", this.onOrientation);
            window.removeEventListener("deviceorientation", this.onOrientation);
            this.notify("off", message);
        }
        async start() {
            if (this.active) return;
            if (!window.isSecureContext || !window.DeviceOrientationEvent || !navigator.geolocation) {
                this.stop("位置情報と方位センサーに対応したスマホのHTTPSページでお試しください。");
                return;
            }
            const id = ++this.serial;
            this.active = true;
            this.notify("waiting", "端末の向きと現在地の使用を許可してください。");
            try {
                const sensor = window.DeviceOrientationEvent;
                if (typeof sensor.requestPermission === "function") {
                    const permission = await sensor.requestPermission(true);
                    if (id !== this.serial) return;
                    if (permission !== "granted") throw new Error("denied");
                }
            } catch {
                if (id === this.serial) this.stop("端末の向きの使用が許可されませんでした。ブラウザの設定をご確認ください。");
                return;
            }
            this.notify("waiting", "現在地を確認中…");
            try {
                navigator.geolocation.getCurrentPosition(({coords}) => {
                    if (id !== this.serial) return;
                    const {latitude,longitude} = coords;
                    this.location = {latitude,longitude};
                    const now = new Date(), y = now.getUTCFullYear();
                    const year = y + (now.getTime()-Date.UTC(y,0,1))/(Date.UTC(y+1,0,1)-Date.UTC(y,0,1));
                    this.correction = declination(latitude,longitude,Math.max(2025,Math.min(2030,year)));
                    this.notify("waiting", "方位を確認中…");
                    window.addEventListener("deviceorientationabsolute", this.onOrientation);
                    window.addEventListener("deviceorientation", this.onOrientation);
                    this.timeout = setTimeout(() => {
                        if (id === this.serial && !this.angles) {
                            this.stop("方位を取得できません。センサーの許可を確認し、画面を上にして再試行してください。");
                        }
                    }, 15000);
                }, error => {
                    if (id === this.serial) this.stop(error.code === 1
                        ? "位置情報が許可されていません。ブラウザの設定をご確認ください。"
                        : "現在地を取得できません。位置情報をオンにして再試行してください。");
                }, {maximumAge: 60000, timeout: 15000, enableHighAccuracy: false});
            } catch {
                if (id === this.serial) this.stop("現在地を取得できません。位置情報の設定をご確認ください。");
            }
        }
        onOrientation(event) {
            if (!this.active || !this.location) return;
            const {alpha,beta,gamma,webkitCompassHeading:heading} = event;
            if (![alpha,beta,gamma].every(Number.isFinite)) return;
            let yaw = alpha * rad;
            if (!event.absolute && event.type !== "deviceorientationabsolute") {
                // Safari's alpha is relative. Align it to the compass with the screen
                // face up once, then track the full rotation even through the zenith.
                if (this.offset == null) {
                    if (!Number.isFinite(heading) || heading < 0 || event.webkitCompassAccuracy < 0) return;
                    if (Math.abs(beta)>25 || Math.abs(gamma)>25) {
                        if (!this.calibrating) this.notify("waiting", "画面を上に向けて、スマホを一度水平にしてください。");
                        this.calibrating = true;
                        return;
                    }
                    this.offset = -heading*rad - yaw;
                }
                yaw += this.offset;
            }
            const first = !this.angles;
            this.angles = [yaw-this.correction, beta*rad, gamma*rad];
            if (first) {
                clearTimeout(this.timeout);
                this.canvas.hidden = false;
            }
        }
        draw(width,height,tanHalf,pixelRatio) {
            if (!this.angles) return null;
            const rotation = window.screen.orientation?.angle ?? window.orientation ?? 0;
            const frame = deviceFrame(...this.angles, rotation*rad);
            const {latitude,longitude} = this.location;
            this.matrix = skyMatrix(frame, toGalactic(latitude, longitude, Date.now()));
            if (this.canvas.width !== width || this.canvas.height !== height) {
                this.canvas.width = width;
                this.canvas.height = height;
            }
            horizon(this.ctx, frame, width, height, tanHalf, pixelRatio);
            const [e,n,u] = frame[2];
            const az = (Math.round(atan2(e,n)/rad)+360)%360;
            const alt = Math.round(atan2(u,hypot(e,n))/rad);
            const label = Math.abs(alt) === 90 ? (alt>0 ? "天頂" : "天底")
                : compassPoints[Math.round(az/45)%8]+" "+az+"°";
            const text = label+"　高度 "+(alt>0 ? "+" : "")+alt+"°";
            if (text !== this.lastLabel) {
                this.notify("on", text);
                this.lastLabel = text;
            }
            return this.matrix;
        }
    }
    globalThis.SkyTracker = SkyTracker;
    if (typeof module !== "undefined") {
        module.exports = {deviceFrame, toGalactic, skyMatrix, declination, horizon};
    }
})();
