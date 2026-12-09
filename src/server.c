#include "server.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <pthread.h>
#include <sys/socket.h>
#include <netinet/in.h>
#include <arpa/inet.h>

#define BACKLOG 8

static const octree_t *g_ot;
static const cage_t   *g_c;
static viewer_state_t  *g_st;
static pthread_mutex_t  g_lock = PTHREAD_MUTEX_INITIALIZER;

static const char *INDEX_HTML =
"<!doctype html><html><head><meta charset='utf-8'>"
"<title>sparseview</title><style>"
"body{margin:0;background:#0b0d12;color:#dfe6f0;font:13px/1.4 system-ui,monospace}"
"#bar{padding:8px 12px;background:#11151f;display:flex;gap:14px;align-items:center;flex-wrap:wrap}"
"#bar b{color:#7fd1ff}#wrap{padding:10px;display:flex;gap:10px;flex-wrap:wrap}"
".panel{background:#06070b;border:1px solid #1d2636;padding:6px}"
".panel h3{margin:2px 0 6px;font-size:12px;color:#9fb4d0;font-weight:600}"
"canvas{display:block;cursor:grab}canvas:active{cursor:grabbing}"
"button{background:#1c2738;color:#dfe6f0;border:1px solid #2f4360;border-radius:4px;padding:4px 10px;cursor:pointer}"
"button:hover{background:#26374f}table{border-collapse:collapse}td,th{padding:1px 8px;font-size:12px}"
".ok{color:#7ee2a8}.no{color:#ff8080}.un{color:#c9c9d2}"
"</style></head><body>"
"<div id='bar'><b>sparseview</b>"
"<span>orbit: left-drag</span><span>dolly: wheel / W S</span><span>pan: right-drag</span>"
"<button id='near'>near</button><button id='far'>far</button>"
"<button id='ref'>toggle reference</button>"
"<button id='shot'>snapshot PNG</button>"
"<span id='info'></span></div>"
"<div id='wrap'>"
"<div class='panel'><h3>sparse octree render</h3><canvas id='c0'></canvas></div>"
"<div class='panel' id='p1'><h3>full-precision reference</h3><canvas id='c1'></canvas></div>"
"<div class='panel'><h3>visible openings (original grid ids)</h3>"
"<table id='holes'><tr><th>id</th><th>anchor voxel</th><th>pixel</th></tr></table>"
"<p class='un'>gray = unobserved (unknown)</p></div>"
"</div><script>"
"const W=384,H=384;"
"const c0=document.getElementById('c0'),c1=document.getElementById('c1');"
"c0.width=c1.width=W;c0.height=c1.height=H;"
"const x0=c0.getContext('2d'),x1=c1.getContext('2d');"
"let showRef=true,drag=null;"
"async function getJSON(u){const r=await fetch(u);return r.json();}"
"async function refresh(){"
" const s=await getJSON('/state');"
" x0.putImageData(decode(s.a),0,0);"
" if(showRef){document.getElementById('p1').style.display='';"
"  x1.putImageData(decode(s.b),0,0);}else{document.getElementById('p1').style.display='none';}"
" document.getElementById('info').textContent="
"  'eye('+s.eye.map(v=>v.toFixed(1)).join(', ')+')  fov '+s.fov.toFixed(1)+"
"  '  ms '+s.ms.toFixed(2)+'  holes '+s.mask.toString(2).padStart(12,'0');"
" const t=document.getElementById('holes');t.innerHTML='<tr><th>id</th><th>anchor voxel</th><th>pixel</th></tr>';"
" s.holes.forEach(h=>{const r=t.insertRow();r.insertCell().textContent=h.id;"
"  r.insertCell().textContent='('+h.anchor.join(', ')+')';"
"  r.insertCell().textContent='('+h.px.join(', ')+')';});"
"}"
"function decode(b64){const bin=atob(b64);const buf=new Uint8ClampedArray(W*H*4);"
" for(let i=0,j=0;i<bin.length;i+=3,j+=4){buf[j]=bin.charCodeAt(i);"
"  buf[j+1]=bin.charCodeAt(i+1);buf[j+2]=bin.charCodeAt(i+2);buf[j+3]=255;}"
" return new ImageData(buf,W,H);}"
"function cmd(q){fetch('/cmd?'+q).then(refresh);}"
"c0.addEventListener('mousedown',e=>{drag={x:e.clientX,y:e.clientY,b:e.button};});"
"window.addEventListener('mouseup',()=>drag=null);"
"window.addEventListener('mousemove',e=>{if(!drag)return;"
" const dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;"
" if(drag.b===0)cmd('orbit&dx='+dx+'&dy='+dy);else cmd('pan&dx='+dx+'&dy='+dy);});"
"c0.addEventListener('wheel',e=>{e.preventDefault();cmd('dolly&dz='+Math.sign(e.deltaY)*40);},{passive:false});"
"window.addEventListener('keydown',e=>{"
" if(e.key==='w'||e.key==='W')cmd('dolly&dz=-40');"
" if(e.key==='s'||e.key==='S')cmd('dolly&dz=40');});"
"document.getElementById('near').onclick=()=>cmd('preset&p=near');"
"document.getElementById('far').onclick=()=>cmd('preset&p=far');"
"document.getElementById('ref').onclick=async()=>{showRef=!showRef;await refresh();};"
"document.getElementById('shot').onclick=()=>window.open('/snapshot.png','_blank');"
"refresh();setInterval(refresh,1500);"
"</script></body></html>";

static void send_all(int fd, const char *buf, size_t n) {
    while (n) { ssize_t k = send(fd, buf, n, 0); if (k <= 0) return; buf += k; n -= (size_t)k; }
}

static void send_str(int fd, const char *s) { send_all(fd, s, strlen(s)); }

static char *url_decode(char *s) {
    char *o = s;
    for (; *s; ++s) {
        if (*s == '+') *o++ = ' ';
        else if (*s == '%' && s[1] && s[2]) {
            char h[3] = {s[1], s[2], 0};
            *o++ = (char)strtol(h, NULL, 16); s += 2;
        } else *o++ = *s;
    }
    *o = 0;
    return s;
}

static int query_int(const char *q, const char *key, int dflt) {
    char pat[32]; snprintf(pat, sizeof pat, "%s=", key);
    const char *p = strstr(q, pat);
    return p ? atoi(p + strlen(pat)) : dflt;
}

static void cam_orbit(camera_t *cam, float ddx, float ddy) {
    vec3_t ctr = cam->target;
    vec3_t off = v3sub(cam->eye, ctr);
    float r = v3len(off);
    float yaw = atan2f(off.x, off.z) + ddx * 0.006f;
    float pol = acosf(fmaxf(-1.0f, fminf(1.0f, off.y / r))) + ddy * 0.006f;
    pol = fmaxf(0.15f, fminf((float)SV_PI - 0.15f, pol));
    cam->eye = v3(ctr.x + r * sinf(pol) * sinf(yaw),
                  ctr.y + r * cosf(pol),
                  ctr.z + r * sinf(pol) * cosf(yaw));
}

static void cam_pan(camera_t *cam, float ddx, float ddy) {
    vec3_t fwd = v3norm(v3sub(cam->target, cam->eye));
    vec3_t right = v3norm(v3cross(fwd, v3(0,1,0)));
    vec3_t up = v3cross(right, fwd);
    float r = v3len(v3sub(cam->target, cam->eye));
    float s = r * 0.0025f;
    vec3_t mv = v3add(v3scale(right, -ddx * s), v3scale(up, ddy * s));
    cam->eye = v3add(cam->eye, mv);
    cam->target = v3add(cam->target, mv);
}

static void cam_dolly(camera_t *cam, float dz) {
    vec3_t fwd = v3norm(v3sub(cam->target, cam->eye));
    float r = v3len(v3sub(cam->target, cam->eye));
    float nr = fmaxf(380.0f, fminf(1400.0f, r + dz));
    cam->eye = v3sub(cam->target, v3scale(fwd, nr));
}

static const char b64[] =
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

static char *base64(const uint8_t *data, size_t n, size_t *out_len) {
    size_t olen = 4 * ((n + 2) / 3);
    char *out = sv_malloc(olen + 1);
    size_t j = 0;
    for (size_t i = 0; i < n; i += 3) {
        uint32_t v = (uint32_t)data[i] << 16;
        if (i + 1 < n) v |= (uint32_t)data[i+1] << 8;
        if (i + 2 < n) v |= data[i+2];
        out[j++] = b64[(v >> 18) & 63];
        out[j++] = b64[(v >> 12) & 63];
        out[j++] = i + 1 < n ? b64[(v >> 6) & 63] : '=';
        out[j++] = i + 2 < n ? b64[v & 63] : '=';
    }
    out[j] = 0;
    *out_len = j;
    return out;
}

static void handle_state(int fd) {
    pthread_mutex_lock(&g_lock);
    camera_t cam = g_st->cam;
    int W = g_st->width, H = g_st->height, th = g_st->threads;
    pthread_mutex_unlock(&g_lock);

    framebuf_t *fs = framebuf_new(W, H);
    framebuf_t *fa = framebuf_new(W, H);
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    render_frame(fs, &cam, BACK_SPARSE, g_ot, g_c, th);
    render_frame(fa, &cam, BACK_ANALYTIC, g_ot, g_c, th);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double ms = (t1.tv_sec - t0.tv_sec) * 1000.0 + (t1.tv_nsec - t0.tv_nsec) / 1e6;

    uint8_t *ra = sv_malloc((size_t)W * H * 3), *rb = sv_malloc((size_t)W * H * 3);
    for (int i = 0; i < W * H; ++i) {
        memcpy(ra + i * 3, fs->px[i].rgb, 3);
        memcpy(rb + i * 3, fa->px[i].rgb, 3);
    }
    /* mark visible opening anchors on the sparse image */
    for (int h = 0; h < SV_NUM_HOLES; ++h) {
        if (fs->visible_anchors[h][0] < 0) continue;
        int ax = fs->visible_anchors[h][0], ay = fs->visible_anchors[h][1];
        for (int dy = -3; dy <= 3; ++dy)
            for (int dx = -3; dx <= 3; ++dx) {
                int x = ax + dx, y = ay + dy;
                if (x < 0 || x >= W || y < 0 || y >= H) continue;
                if (abs(dx) == 3 || abs(dy) == 3) {
                    uint8_t *p = ra + ((size_t)y * W + x) * 3;
                    p[0] = 255; p[1] = 210; p[2] = 60;
                }
            }
    }
    size_t la, lb;
    char *ba = base64(ra, (size_t)W * H * 3, &la);
    char *bb = base64(rb, (size_t)W * H * 3, &lb);

    char holes[4096]; size_t hn = 0;
    holes[0] = 0;
    for (int h = 0; h < SV_NUM_HOLES; ++h) {
        if (fs->visible_anchors[h][0] < 0) continue;
        vec3_t av = g_c->hole_anchor_voxel[h];
        hn += (size_t)snprintf(holes + hn, sizeof(holes) - hn,
            "%s{\"id\":%d,\"anchor\":[%d,%d,%d],\"px\":[%d,%d]}",
            hn ? "," : "", h, (int)av.x, (int)av.y, (int)av.z,
            fs->visible_anchors[h][0], fs->visible_anchors[h][1]);
    }

    size_t cap = la + lb + 4096;
    char *body = sv_malloc(cap);
    int blen = snprintf(body, cap,
        "{\"a\":\"%s\",\"b\":\"%s\",\"mask\":%u,\"ms\":%.3f,\"fov\":%.2f,"
        "\"eye\":[%.2f,%.2f,%.2f],\"holes\":[%s]}",
        ba, bb, fs->visible_mask, ms, cam.fov_y_deg,
        cam.eye.x, cam.eye.y, cam.eye.z, holes);
    char hdr[256];
    int hlen = snprintf(hdr, sizeof hdr,
        "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\n"
        "Content-Length: %d\r\nConnection: close\r\n\r\n", blen);
    send_all(fd, hdr, (size_t)hlen);
    send_all(fd, body, (size_t)blen);

    sv_free(body, cap); sv_free(ba, la + 1); sv_free(bb, lb + 1);
    sv_free(ra, (size_t)W*H*3); sv_free(rb, (size_t)W*H*3);
    framebuf_free(fs); framebuf_free(fa);
}

static void handle_snapshot(int fd) {
    camera_t cam;
    pthread_mutex_lock(&g_lock); cam = g_st->cam; pthread_mutex_unlock(&g_lock);
    int W = 640, H = 640;
    framebuf_t *fs = framebuf_new(W, H);
    framebuf_t *fa = framebuf_new(W, H);
    render_frame(fs, &cam, BACK_SPARSE, g_ot, g_c, g_st->threads);
    render_frame(fa, &cam, BACK_ANALYTIC, g_ot, g_c, g_st->threads);
    int cw, ch;
    uint8_t *img = build_comparison_rgb(fs, fa, &cw, &ch);
    char tmp[256]; snprintf(tmp, sizeof tmp, "/tmp/sv_snap_%d.png", (int)getpid());
    write_png(tmp, img, cw, ch, cw * 3);
    FILE *f = fopen(tmp, "rb");
    fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
    uint8_t *buf = sv_malloc((size_t)sz);
    fread(buf, 1, (size_t)sz, f); fclose(f);
    char hdr[256];
    int hl = snprintf(hdr, sizeof hdr,
        "HTTP/1.1 200 OK\r\nContent-Type: image/png\r\nContent-Length: %ld\r\n"
        "Connection: close\r\n\r\n", sz);
    send_all(fd, hdr, (size_t)hl);
    send_all(fd, (const char *)buf, (size_t)sz);
    sv_free(buf, (size_t)sz); sv_free(img, (size_t)cw * ch * 3);
    framebuf_free(fs); framebuf_free(fa);
}

static void handle_cmd(int fd, const char *q) {
    pthread_mutex_lock(&g_lock);
    camera_t *cam = &g_st->cam;
    if (strncmp(q, "orbit", 5) == 0)
        cam_orbit(cam, (float)query_int(q, "dx", 0), (float)query_int(q, "dy", 0));
    else if (strncmp(q, "pan", 3) == 0)
        cam_pan(cam, (float)query_int(q, "dx", 0), (float)query_int(q, "dy", 0));
    else if (strncmp(q, "dolly", 5) == 0)
        cam_dolly(cam, (float)query_int(q, "dz", 0));
    else if (strncmp(q, "preset", 6) == 0) {
        vec3_t ctr = cam->target;
        int near = strstr(q, "near") != NULL;
        vec3_t fwd = v3norm(v3sub(cam->eye, ctr));
        cam->eye = v3add(ctr, v3scale(fwd, near ? 430.0f : 980.0f));
    }
    pthread_mutex_unlock(&g_lock);
    send_str(fd, "HTTP/1.1 200 OK\r\nContent-Length: 2\r\nConnection: close\r\n\r\nok");
}

static void *client_main(void *arg) {
    int fd = (intptr_t)arg;
    char req[4096];
    ssize_t n = recv(fd, req, sizeof(req) - 1, 0);
    if (n <= 0) { close(fd); return NULL; }
    req[n] = 0;
    char *path = req + 4;
    char *end = strstr(path, " ");
    if (end) *end = 0;
    url_decode(path);

    if (strcmp(path, "/") == 0 || strcmp(path, "/index.html") == 0) {
        char hdr[256];
        int hl = snprintf(hdr, sizeof hdr,
            "HTTP/1.1 200 OK\r\nContent-Type: text/html\r\nContent-Length: %zu\r\n"
            "Connection: close\r\n\r\n", strlen(INDEX_HTML));
        send_all(fd, hdr, (size_t)hl);
        send_str(fd, INDEX_HTML);
    } else if (strncmp(path, "/state", 6) == 0) {
        handle_state(fd);
    } else if (strncmp(path, "/cmd", 4) == 0) {
        char *q = strchr(path, '?');
        handle_cmd(fd, q ? q + 1 : "");
    } else if (strncmp(path, "/snapshot.png", 13) == 0) {
        handle_snapshot(fd);
    } else {
        send_str(fd, "HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n");
    }
    close(fd);
    return NULL;
}

void server_run(const octree_t *ot, const cage_t *c, viewer_state_t *st,
                int port) {
    g_ot = ot; g_c = c; g_st = st;
    int srv = socket(AF_INET, SOCK_STREAM, 0);
    int one = 1;
    setsockopt(srv, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
    struct sockaddr_in addr = {0};
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = htons((uint16_t)port);
    if (bind(srv, (struct sockaddr *)&addr, sizeof addr) < 0) {
        perror("bind"); exit(1);
    }
    listen(srv, BACKLOG);
    fprintf(stderr, "sparseview inspector on http://127.0.0.1:%d\n", port);
    for (;;) {
        int fd = accept(srv, NULL, NULL);
        if (fd < 0) continue;
        pthread_t th;
        pthread_create(&th, NULL, client_main, (void *)(intptr_t)fd);
        pthread_detach(th);
    }
}
