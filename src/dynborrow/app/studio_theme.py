"""Look of the Studio dashboard (app/studio.py): one stylesheet and a few lines of browser script.

Layout: a slim header; a left column with the methods (tick to include, click to open); the main area with the data
and decision settings on top and the results below; an assistant panel at the bottom right."""

STUDIO_CSS = r"""
:root{--bg:#F5F6F8;--panel:#FFFFFF;--line:#E5E7EB;--line2:#EEF0F3;--ink:#14213D;--ink2:#374151;--muted:#6B7280;--faint:#9CA3AF;
      --accent:#1F5FA8;--accent-dk:#174B86;--accent-soft:#EAF1FB;--accent-line:#C9DAF3;--warm:#C7612B;--warm-soft:#FFF4EC;
      --ok:#1F8A5B;--ok-soft:#E7F6EE;--bad:#B42318;--bad-soft:#FDECEA;--warn:#A16207;--warn-soft:#FEF6E4;
      --sans:'IBM Plex Sans',system-ui,-apple-system,'Segoe UI',sans-serif;--mono:'JetBrains Mono',ui-monospace,SFMono-Regular,monospace}
html,body{background:var(--bg);color:var(--ink);font-family:var(--sans);font-size:15px}
body{margin:0} .container-fluid{padding:0!important}
.studio{min-height:100vh}
/* header */
.studio-header{height:58px;background:var(--panel);border-bottom:1px solid var(--line);display:flex;align-items:center;gap:18px;padding:0 22px;position:sticky;top:0;z-index:20}
.brand{display:flex;align-items:center;gap:10px;min-width:250px}
.brand-mark{width:28px;height:28px;border-radius:8px;background:linear-gradient(135deg,#1F5FA8 0%,#C7612B 100%);flex:none}
.brand-name{font-weight:600;font-size:1.05rem;color:var(--ink);letter-spacing:.005em}
.brand-sub{font-size:.76rem;color:var(--muted);margin-left:2px}
.hdr-data{display:flex;align-items:center;gap:10px;min-width:0;flex:1}
.hdr-chip{display:inline-flex;align-items:center;gap:8px;padding:5px 12px;border-radius:999px;background:var(--bg);border:1px solid var(--line);font-size:.83rem;color:var(--ink2);max-width:640px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
.hdr-chip b{color:var(--ink);font-weight:600}
.linkbtn{background:none;border:none;color:var(--accent);font-weight:500;font-size:.83rem;padding:4px 6px;cursor:pointer;border-radius:6px}
.linkbtn:hover{background:var(--accent-soft)}
.hdr-right{display:flex;align-items:center;gap:8px;margin-left:auto}
.btn-ghost{background:none!important;border:1px solid var(--line)!important;color:var(--ink2)!important;border-radius:9px!important;font-size:.83rem!important;padding:5px 12px!important;font-weight:500!important}
.btn-ghost:hover{background:var(--bg)!important}
/* start screen */
.start{max-width:1120px;margin:0 auto;padding:44px 28px 80px}
.start h1{font-size:1.85rem;font-weight:600;margin:0 0 6px;letter-spacing:-.01em}
.start .lead{color:var(--muted);font-size:1rem;margin:0 0 28px;max-width:70ch}
.start-grid{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:24px;align-items:start}
.sec-label{font-size:.72rem;letter-spacing:.09em;text-transform:uppercase;color:var(--muted);font-weight:600;margin:0 0 10px}
.ex-title{font-weight:600;font-size:.93rem;line-height:1.3;color:var(--ink)}
.ex-id{font-family:var(--mono);font-size:.72rem;color:var(--faint)}
.upload-card{background:var(--panel);border:1px solid var(--line);border-radius:14px;padding:18px}
.upload-card p{font-size:.86rem;color:var(--ink2)}
/* chips */
.chip{display:inline-flex;align-items:center;gap:4px;font-size:.72rem;padding:2px 8px;border-radius:999px;background:#F3F4F6;color:#4B5563;border:1px solid var(--line);white-space:nowrap;line-height:1.45}
.chip.blue{background:var(--accent-soft);color:var(--accent-dk);border-color:var(--accent-line)}
.chip.warm{background:var(--warm-soft);color:#9A3412;border-color:#FBD5BC}
.chip.ok{background:var(--ok-soft);color:#166534;border-color:#BBE5CC}
.chip.bad{background:var(--bad-soft);color:#991B1B;border-color:#F5C2BD}
.chip.warn{background:var(--warn-soft);color:#854D0E;border-color:#F3DDA8}
/* workspace */
.workspace{display:grid;grid-template-columns:330px minmax(0,1fr);min-height:calc(100vh - 58px)}
.ws-left{background:var(--panel);border-right:1px solid var(--line);position:sticky;top:58px;height:calc(100vh - 58px);display:flex;flex-direction:column}
.ws-left-scroll{overflow-y:auto;padding:16px 14px 12px;flex:1}
.ws-left-foot{border-top:1px solid var(--line);padding:12px 14px 14px;background:var(--panel)}
.ws-main{padding:18px 28px 120px;min-width:0}
.ws-main-inner{max-width:1180px;margin:0 auto}
.panel-title{display:flex;align-items:baseline;justify-content:space-between;margin:2px 4px 10px}
.panel-title h2{font-size:1rem;font-weight:600;margin:0}
.panel-title span{font-size:.76rem;color:var(--muted)}
.group-label{font-size:.68rem;letter-spacing:.09em;text-transform:uppercase;color:var(--muted);font-weight:600;margin:14px 6px 6px}
.mrow{display:flex;gap:10px;padding:9px 10px;border-radius:11px;cursor:pointer;border:1px solid transparent;align-items:flex-start;user-select:none}
.mrow:hover{background:#F6F7F9}
.mrow.sel{background:var(--accent-soft);border-color:var(--accent-line)}
.mrow.locked{cursor:default}
.mrow.locked:hover{background:transparent}
.cb{width:18px;height:18px;border-radius:5px;border:1.5px solid #9CA3AF;flex:none;margin-top:2px;display:flex;align-items:center;justify-content:center;color:#fff;font-size:12px;line-height:1}
.mrow.sel .cb{background:var(--accent);border-color:var(--accent)}
.mrow.locked .cb{background:#D1D5DB;border-color:#D1D5DB}
.mtext{min-width:0;flex:1}
.mname{font-weight:600;font-size:.88rem;color:var(--ink);line-height:1.3}
.mwhy{font-size:.76rem;color:var(--muted);margin-top:2px;line-height:1.35}
.mwarn{font-size:.74rem;color:var(--warn);margin-top:2px;line-height:1.35}
.mmeta{display:flex;gap:5px;margin-top:6px;flex-wrap:wrap;align-items:center}
.mopen{color:var(--faint);font-size:1.15rem;line-height:1;padding:2px 4px;border-radius:6px;flex:none}
.mopen:hover{color:var(--accent);background:#fff}
.mres{font-size:.76rem;font-weight:600;font-variant-numeric:tabular-nums}
.mres.meets{color:var(--ok)} .mres.not{color:var(--muted)} .mres.fail{color:var(--bad)}
.mval{margin:2px 0 8px 38px;padding:8px 10px;background:#FAFBFC;border:1px solid var(--line);border-radius:10px;font-size:.78rem;color:var(--ink2)}
.mset{font-size:.76rem;margin:-2px 0 8px 34px}
.mset .err{color:var(--bad)}
.mval-row{display:flex;align-items:center;gap:8px;flex-wrap:wrap}
.mval label{font-weight:600;color:var(--ink)}
.mval input{width:86px;border:1px solid #D1D5DB;border-radius:8px;padding:3px 8px;font-size:.82rem;font-variant-numeric:tabular-nums}
.mval input:focus{outline:none;border-color:var(--accent);box-shadow:0 0 0 3px rgba(31,95,168,.15)}
.mval .hint{color:var(--muted);margin-top:4px;line-height:1.35}
.mval .live{color:var(--accent-dk);font-weight:500}
.mval .err{color:var(--bad);margin-top:4px}
.hidden-list summary{font-size:.76rem;color:var(--muted);cursor:pointer;margin:12px 6px 4px}
.hidden-list li{font-size:.74rem;color:var(--muted);margin:3px 0}
.btn-run{display:block;width:100%;background:var(--accent);color:#fff;border:none;border-radius:11px;padding:11px 14px;font-weight:600;font-size:.93rem;cursor:pointer}
.btn-run:hover{background:var(--accent-dk)}
.btn-run[disabled]{background:#9CA3AF;cursor:not-allowed}
.foot-note{font-size:.74rem;color:var(--muted);margin-top:7px;text-align:center}
/* setup bar */
.setup{display:grid;grid-template-columns:1.35fr 1.15fr 1fr;gap:14px;margin-bottom:16px}
.setup.two{grid-template-columns:1.35fr 1fr}
.scard{background:var(--panel);border:1px solid var(--line);border-radius:14px;padding:13px 16px;min-width:0}
.kick{font-size:.66rem;letter-spacing:.1em;text-transform:uppercase;color:var(--muted);font-weight:600;margin-bottom:5px}
.scard .t{font-weight:600;font-size:.92rem;line-height:1.3}
.scard .s{font-size:.8rem;color:var(--ink2);margin-top:3px;line-height:1.4}
.scard .m{font-size:.76rem;color:var(--muted);margin-top:5px;line-height:1.35}
.seg{display:inline-flex;background:var(--bg);border:1px solid var(--line);border-radius:10px;padding:3px;gap:2px;margin-top:6px;flex-wrap:wrap}
.seg button{border:none;background:none;padding:5px 11px;border-radius:8px;font-size:.8rem;color:var(--ink2);cursor:pointer;font-weight:500}
.seg button.on{background:#fff;color:var(--accent-dk);box-shadow:0 1px 3px rgba(20,33,61,.12);font-weight:600}
.cut{display:flex;align-items:center;gap:8px;margin-top:6px;font-size:.84rem;flex-wrap:wrap}
.cut input{width:78px;border:1px solid #D1D5DB;border-radius:8px;padding:4px 8px;font-size:.88rem;font-variant-numeric:tabular-nums}
/* cards */
.card2{background:var(--panel);border:1px solid var(--line);border-radius:14px;margin-bottom:16px;overflow:hidden}
.card2-h{display:flex;align-items:center;gap:10px;padding:13px 18px;border-bottom:1px solid var(--line2)}
.card2-h h3{font-size:.95rem;font-weight:600;margin:0}
.card2-h .sub{font-size:.78rem;color:var(--muted)}
.card2-h .right{margin-left:auto;display:flex;gap:8px;align-items:center}
.card2-b{padding:14px 18px}
.headline{display:flex;gap:16px;align-items:flex-start;padding:16px 20px}
.headline .big{font-size:1.2rem;font-weight:600;line-height:1.35;color:var(--ink)}
.headline .rule{font-size:.82rem;color:var(--muted);margin-top:4px}
.headline .anchor{font-size:.88rem;color:var(--ink2);margin-top:6px}
.headline .act{margin-left:auto;display:flex;flex-direction:column;gap:8px;align-items:flex-end;flex:none}
.btn2{border:1px solid var(--accent-line);background:#fff;color:var(--accent-dk);border-radius:10px;padding:7px 13px;font-size:.84rem;font-weight:600;cursor:pointer;white-space:nowrap}
.btn2:hover{background:var(--accent-soft)}
.btn2.primary{background:var(--accent);color:#fff;border-color:var(--accent)}
.btn2.primary:hover{background:var(--accent-dk)}
.btn2[disabled]{opacity:.55;cursor:not-allowed}
/* tables */
.t2{width:100%;border-collapse:collapse;font-size:.85rem}
.t2 th{font-size:.68rem;letter-spacing:.07em;text-transform:uppercase;color:var(--muted);font-weight:600;text-align:left;padding:8px 10px;border-bottom:1px solid var(--line);white-space:nowrap;background:#FAFBFC}
.t2 td{padding:9px 10px;border-bottom:1px solid var(--line2);vertical-align:top}
.t2 tr:last-child td{border-bottom:none}
.t2 td.num{font-variant-numeric:tabular-nums;white-space:nowrap}
.t2 tr.anchor td{color:var(--ink2);background:#FCFCFD}
.t2 .mlink{color:var(--ink);font-weight:600;cursor:pointer;text-decoration:none;border-bottom:1px dashed var(--faint)}
.t2 .mlink:hover{color:var(--accent);border-bottom-color:var(--accent)}
.dot{display:inline-block;width:9px;height:9px;border-radius:50%;margin-right:7px;vertical-align:middle}
.note{font-size:.76rem;color:var(--muted);margin-top:10px;line-height:1.45}
/* method page */
.crumb{font-size:.82rem;margin-bottom:10px}
.mhead{display:flex;align-items:flex-start;gap:14px;margin-bottom:14px}
.mhead h1{font-size:1.45rem;font-weight:600;margin:0;letter-spacing:-.005em}
.mhead .how{color:var(--ink2);font-size:.92rem;margin-top:4px;max-width:78ch;line-height:1.45}
.kpis{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px;margin-bottom:16px}
.kpi2{background:var(--panel);border:1px solid var(--line);border-radius:14px;padding:12px 15px}
.kpi2 .l{font-size:.68rem;letter-spacing:.08em;text-transform:uppercase;color:var(--muted);font-weight:600}
.kpi2 .v{font-size:1.45rem;font-weight:600;margin-top:4px;font-variant-numeric:tabular-nums;line-height:1.2}
.kpi2 .d{font-size:.78rem;color:var(--muted);margin-top:3px;line-height:1.35}
.kpi2.good{border-top:3px solid var(--ok)} .kpi2.plain{border-top:3px solid var(--accent)} .kpi2.no{border-top:3px solid #9CA3AF}
.kpis.res{grid-template-columns:repeat(var(--kpi-n,3),minmax(0,1fr));margin:12px 0 0}
.kpi2.warn{border-top:3px solid var(--warn)} .kpi2.bad{border-top:3px solid var(--bad)}
.kpis.res .v{font-size:1.25rem}
.two-col{display:grid;grid-template-columns:minmax(0,1.05fr) minmax(0,1fr);gap:16px}
.ptable td.p{font-family:var(--mono);font-size:.78rem;white-space:nowrap}
.ptable td.e{color:var(--ink2);font-size:.8rem;line-height:1.4}
.src{font-size:.7rem;color:var(--muted)}
.inline-edit{display:flex;align-items:center;gap:6px;flex-wrap:wrap}
.inline-edit input{width:84px;border:1px solid #D1D5DB;border-radius:8px;padding:3px 8px;font-size:.82rem}
.inline-edit select{border:1px solid #D1D5DB;border-radius:8px;padding:3px 6px;font-size:.82rem;background:#fff;max-width:180px}
.inline-edit .fld{display:inline-flex;flex-direction:column;gap:1px;margin:0}
.inline-edit .fld .fl{font-size:.68rem;color:var(--muted);line-height:1.2}
.trow{margin:6px 0}
.trow select{max-width:300px}
.inline-edit input.tvals{width:260px;max-width:100%}
.tscroll{overflow-x:auto}
.tgrid th:first-child{background:#FAFBFC}
.tgrid td.gmet{background:var(--ok-soft);color:#166534;font-weight:600}
.tgrid td.gno{background:#F9FAFB;color:var(--ink2)}
ul.twarn{margin:4px 0 0;padding-left:16px;max-width:260px}
ul.err{color:var(--bad);font-size:.8rem;margin:6px 0;padding-left:18px}
.inline-edit .pfx{font-family:var(--mono);font-size:.8rem;color:var(--ink2);align-self:flex-end;padding-bottom:5px}
.ptable .err{color:var(--bad);font-size:.74rem;margin-top:3px}
.ptable td:nth-child(3){min-width:230px}
.ptable td:nth-child(3) .src{white-space:nowrap}
@media (max-width:760px){.ptable td:nth-child(3){min-width:160px}.ptable td:nth-child(3) .src{white-space:normal}}
/* progress / empty */
.ready{display:flex;gap:24px;align-items:flex-start;padding:22px}
.ready h2{font-size:1.2rem;font-weight:600;margin:0 0 6px}
.ready ul{margin:8px 0 0;padding-left:18px;font-size:.88rem;color:var(--ink2)} .ready li{margin:3px 0}
.prog{list-style:none;padding:0;margin:0}
.prog li{display:flex;align-items:center;gap:10px;padding:8px 0;border-bottom:1px solid var(--line2);font-size:.88rem}
.prog li:last-child{border-bottom:none}
.prog .st{margin-left:auto;font-size:.78rem;color:var(--muted)}
.spin{width:14px;height:14px;border:2px solid #CBD5E1;border-top-color:var(--accent);border-radius:50%;animation:sp .8s linear infinite;display:inline-block;flex:none}
@keyframes sp{to{transform:rotate(360deg)}}
.okmark{color:var(--ok);font-weight:700} .failmark{color:var(--bad);font-weight:700} .waitmark{color:var(--faint)}
.banner{display:flex;align-items:center;gap:12px;background:var(--warn-soft);border:1px solid #F3DDA8;color:#713F12;border-radius:12px;padding:10px 14px;margin-bottom:14px;font-size:.86rem}
.banner .btn2{margin-left:auto}
.callout2{border-radius:12px;padding:12px 15px;font-size:.88rem;background:var(--accent-soft);border:1px solid var(--accent-line);color:var(--ink)}
.callout2.bad{background:var(--bad-soft);border-color:#F5C2BD}
.callout2.warn{background:var(--warn-soft);border-color:#F3DDA8}
.explain p{line-height:1.6;margin-bottom:.6rem;font-size:.92rem}
.verified{font-size:.74rem;color:#166534;background:var(--ok-soft);border:1px solid #BBE5CC;border-radius:999px;padding:2px 9px}
.unverified{font-size:.74rem;color:#991B1B;background:var(--bad-soft);border:1px solid #F5C2BD;border-radius:999px;padding:2px 9px}
/* assistant */
.chat-fab{position:fixed;right:24px;bottom:22px;z-index:40;background:var(--ink);color:#fff;border:none;border-radius:999px;padding:12px 18px;font-weight:600;font-size:.9rem;box-shadow:0 8px 24px rgba(20,33,61,.25);cursor:pointer;display:flex;align-items:center;gap:8px}
.chat-fab:hover{background:#1E2F55}
.chat-fab .spark{color:#F6B28A}
.chat-panel{position:fixed;right:24px;bottom:78px;width:410px;height:min(600px,calc(100vh - 120px));background:#fff;border:1px solid var(--line);border-radius:16px;box-shadow:0 18px 48px rgba(20,33,61,.22);z-index:41;display:none;flex-direction:column;overflow:hidden}
.chat-panel.open{display:flex}
.chat-head{display:flex;align-items:center;gap:8px;padding:12px 14px;border-bottom:1px solid var(--line2)}
.chat-head .t{font-weight:600;font-size:.95rem}
.chat-head .m{font-size:.72rem;color:var(--muted)}
.chat-x{margin-left:auto;background:none;border:none;font-size:1.3rem;color:var(--muted);cursor:pointer;line-height:1;padding:2px 6px;border-radius:6px}
.chat-x:hover{background:var(--bg)}
.chat-log{flex:1;overflow-y:auto;padding:12px 14px;display:flex;flex-direction:column;gap:10px;background:#FBFBFC}
.msg{max-width:90%;font-size:.86rem;line-height:1.5;padding:9px 12px;border-radius:14px}
.msg p{margin:0 0 .45rem} .msg p:last-child{margin-bottom:0} .msg ul{margin:.2rem 0 .4rem;padding-left:18px}
.msg.user{align-self:flex-end;background:var(--accent);color:#fff;border-bottom-right-radius:4px}
.msg.bot{align-self:flex-start;background:#fff;border:1px solid var(--line);color:var(--ink);border-bottom-left-radius:4px}
.msg.note{align-self:center;background:none;color:var(--muted);font-size:.76rem;padding:2px 6px;text-align:center}
.msg .acts{display:flex;flex-wrap:wrap;gap:6px;margin-top:8px}
.msg .acts button{font-size:.76rem;border:1px solid var(--accent-line);background:var(--accent-soft);color:var(--accent-dk);border-radius:999px;padding:3px 10px;cursor:pointer;font-weight:600}
.msg .acts button:hover{background:#DCE8F8}
.msg .meta{font-size:.68rem;color:var(--faint);margin-top:6px}
.typing{display:flex;gap:4px;align-items:center}
.typing i{width:6px;height:6px;border-radius:50%;background:#9CA3AF;display:inline-block;animation:bl 1.2s infinite ease-in-out}
.typing i:nth-child(2){animation-delay:.15s} .typing i:nth-child(3){animation-delay:.3s}
@keyframes bl{0%,80%,100%{opacity:.25}40%{opacity:1}}
.chat-sugg{display:flex;flex-wrap:wrap;gap:6px;padding:8px 12px 0}
.chat-sugg button{font-size:.75rem;border:1px solid var(--line);background:#fff;color:var(--ink2);border-radius:999px;padding:4px 10px;cursor:pointer}
.chat-sugg button:hover{border-color:var(--accent-line);color:var(--accent-dk)}
.chat-input{display:flex;gap:8px;align-items:flex-end;padding:10px 12px 12px}
.chat-input .form-group{margin:0;flex:1}
.chat-input textarea{border-radius:12px!important;font-size:.86rem!important;resize:none;border-color:#D1D5DB!important}
.chat-input .btn{border-radius:10px;background:var(--accent);color:#fff;border:none;font-weight:600;font-size:.84rem;padding:8px 14px}
.chat-input .btn:hover{background:var(--accent-dk);color:#fff}
.modal-content{border-radius:16px;border:1px solid var(--line)}
.modal-title{font-weight:600}
.confirm-list{list-style:none;padding:0;margin:8px 0 12px}
.confirm-list li{display:flex;gap:10px;padding:7px 0;border-bottom:1px solid var(--line2);font-size:.88rem}
.confirm-list li:last-child{border-bottom:none}
.confirm-list .set{margin-left:auto;color:var(--muted);font-size:.8rem;text-align:right}
.shiny-notification{border-radius:12px}
/* v2 additions */
.ex-group{margin-bottom:18px}
.tpl-links{margin-top:12px;font-size:.8rem;line-height:1.7}
.tpl-links a{color:var(--accent);text-decoration:none;font-weight:500}
.tpl-links a:hover{text-decoration:underline}
.steps{margin:0;padding-left:18px;font-size:.86rem;color:var(--ink2)} .steps li{margin:4px 0}
.selrow{font-size:.76rem;color:var(--muted);margin:-4px 6px 6px}
.selrow a{color:var(--accent);cursor:pointer;text-decoration:none} .selrow a:hover{text-decoration:underline}
.warnmark{color:var(--warn);font-weight:700}
.headline .caut{margin-top:8px;padding:8px 11px;background:var(--warn-soft);border:1px solid #F3DDA8;border-radius:10px;font-size:.84rem;color:#713F12}
.headline .caut div{margin:2px 0}
.headline .act .btn2,.headline .act a.btn2{width:200px;text-align:center}
.spec{width:100%;font-size:.86rem;border-collapse:collapse}
.spec td{padding:5px 8px;border-bottom:1px solid var(--line2);vertical-align:top}
.spec td.k{color:var(--muted);width:110px;font-size:.78rem;text-transform:uppercase;letter-spacing:.06em;font-weight:600}
.confirm-list li{align-items:flex-start}
.confirm-list .dot{margin-top:6px}
details.more summary,details.data-details summary{cursor:pointer;font-size:.84rem;color:var(--accent-dk);font-weight:600;margin:10px 0 6px}
details.data-details{padding:4px 18px 12px}
.callout2 ul{margin:4px 0 0;padding-left:18px}
/* the assistant docks on the right and the page makes room for it */
body.chat-open .ws-main{padding-right:452px}
body.chat-open .chat-fab{display:none}
body.chat-open .setup{display:none}
.chat-panel{top:70px;bottom:16px;right:16px;height:auto;width:420px}
@media (max-width:1100px){.setup{grid-template-columns:1fr}.kpis{grid-template-columns:repeat(2,minmax(0,1fr))}.two-col{grid-template-columns:1fr}.start-grid{grid-template-columns:1fr}}
/* the primary analysis, the conclusion rules, the checks and one row per analysis */
.prim{border:1px solid var(--accent-line);background:#fff;color:var(--accent-dk);border-radius:999px;padding:1px 9px;font-size:.72rem;font-weight:600;cursor:pointer;margin-right:7px;vertical-align:1px}
.prim:hover{background:var(--accent-soft)}
.prim.on{background:var(--accent);border-color:var(--accent);color:#fff}
button.prim-chip{cursor:pointer;font-weight:600;color:var(--accent-dk);background:#fff;border-color:var(--accent-line)}
button.prim-chip.on{background:var(--accent);border-color:var(--accent);color:#fff}
li.prim-on{background:var(--accent-soft);border-radius:8px;padding:4px 6px;margin-left:-6px!important}
.prim-line{font-size:.86rem;color:var(--ink2);margin:8px 0 0}
.prim-line.need{color:var(--warn);font-weight:600}
.btn2[disabled].primary{background:#9CA3AF;border-color:#9CA3AF}
.vchip{cursor:help}
.vnote{display:none;font-size:.72rem;color:var(--ink2);background:#FAFBFC;border:1px solid var(--line);border-radius:8px;padding:6px 8px;margin-top:6px;line-height:1.4}
.vnote.show{display:block}
.vsource{font-size:.68rem;color:var(--faint);margin:10px 6px 4px;line-height:1.35}
.hidden-list .hl-group{font-size:.66rem;letter-spacing:.08em;text-transform:uppercase;color:var(--faint);font-weight:600;margin:8px 6px 2px}
.hidden-list ul{margin:0 0 4px;padding-left:18px}
.spec.rules td{font-size:.84rem}
.rule-kick .kick{margin-bottom:2px}
.card2.rule-holds{border-left:4px solid var(--ok)} .card2.rule-discuss{border-left:4px solid var(--warn)}
.card2.rule-not_met{border-left:4px solid #9CA3AF} .card2.rule-no_result{border-left:4px solid var(--bad)}
.kpi2.warnt{border-top:3px solid var(--warn)}
details.checks{padding:0}
details.checks>summary{list-style:none;display:flex;align-items:center;gap:10px;padding:11px 16px;cursor:pointer;flex-wrap:wrap}
details.checks>summary::-webkit-details-marker{display:none}
.ck-title{font-weight:600;font-size:.92rem;margin-right:4px}
.ck-row{display:flex;flex-wrap:wrap;gap:6px;flex:1;min-width:0}
.ck-more{margin-left:auto;font-size:.78rem;color:var(--accent-dk);font-weight:600}
details.checks[open] .ck-more{visibility:hidden}
.ck{display:inline-flex;align-items:center;gap:6px;font-size:.76rem;padding:3px 10px;border-radius:999px;border:1px solid var(--line);background:#F3F4F6;color:#374151;white-space:nowrap}
.ck .st{font-weight:700}
.ck.fail{background:var(--bad-soft);border-color:#F5C2BD;color:#991B1B} .ck.attn{background:var(--warn-soft);border-color:#F3DDA8;color:#854D0E}
.ck.info{background:var(--accent-soft);border-color:var(--accent-line);color:var(--accent-dk)} .ck.pass{background:var(--ok-soft);border-color:#BBE5CC;color:#166534}
.ck.nr,.ck.na{background:#F3F4F6;color:#6B7280}
.ck-list{list-style:none;margin:0;padding:4px 16px 12px;border-top:1px solid var(--line2)}
.ck-list>li{display:grid;grid-template-columns:118px minmax(0,1fr);gap:10px;padding:9px 0;border-bottom:1px solid var(--line2);font-size:.86rem;align-items:start}
.ck-list>li:last-child{border-bottom:none}
.ck-list>li>.ck{justify-content:center}
.ck-line{color:var(--ink2);margin-top:2px;line-height:1.45}
.ck-items{margin:4px 0 0;padding-left:18px;color:var(--ink2);font-size:.82rem}
.ck-links .linkbtn{padding:2px 0;margin-right:12px}
.scorecard{padding-top:8px;container-type:inline-size}
.sc-grid{display:grid;grid-template-columns:96px minmax(110px,1.2fr) minmax(120px,1.8fr) 150px 70px 128px 104px;grid-template-areas:"role name bar est ev tag ess";gap:10px;align-items:center}
.sc-grid>:nth-child(1){grid-area:role} .sc-grid>:nth-child(2){grid-area:name} .sc-grid>:nth-child(3){grid-area:bar}
.sc-grid>:nth-child(4){grid-area:est} .sc-grid>:nth-child(5){grid-area:ev} .sc-grid>:nth-child(6){grid-area:tag} .sc-grid>:nth-child(7){grid-area:ess}
.sc-head{padding:0 10px 6px;border-bottom:1px solid var(--line)}
.sc-row{border-bottom:1px solid var(--line2)}
.sc-row>summary{list-style:none;cursor:pointer;padding:9px 10px;border-radius:8px}
.sc-row>summary::-webkit-details-marker{display:none}
.sc-row>summary:hover{background:#F8FAFC}
.sc-row[open]>summary{background:var(--accent-soft)}
.sc-row.flash>summary{box-shadow:0 0 0 2px var(--accent)}
.role{font-size:.66rem;letter-spacing:.06em;text-transform:uppercase;font-weight:700;padding:2px 7px;border-radius:6px;text-align:center}
.role.primary{background:var(--accent);color:#fff} .role.sensitivity{background:#EEF2F7;color:#374151} .role.benchmark{background:#F3F4F6;color:#6B7280}
.sc-name{font-weight:600;font-size:.88rem;min-width:0;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
.ibar{position:relative;height:18px}
.ibar .zero{position:absolute;top:0;bottom:0;width:0;border-left:1px dashed #9CA3AF}
.ibar .ci{position:absolute;top:8px;height:2px;background:#6B7280;border-radius:1px}
.ibar .pt{position:absolute;top:3px;width:12px;height:12px;margin-left:-6px;border-radius:50%;border:2px solid var(--ink);background:#fff}
.ibar .pt.met{background:var(--ink)}
.axis{position:relative;height:14px;font-size:.66rem;color:var(--muted)}
.axis span{position:absolute;transform:translateX(-50%);white-space:nowrap}
.axis span:first-child{transform:none} .axis span:last-child{transform:translateX(-100%)}
.sc-est{font-variant-numeric:tabular-nums;font-size:.86rem;display:flex;flex-direction:column;line-height:1.25}
.sc-ev{font-variant-numeric:tabular-nums;font-size:.84rem}
.sc-tag{justify-self:start} .chip.ok{background:var(--ok-soft);color:#166534;border-color:#BBE5CC}
.chip.plain{background:#F3F4F6} .chip.bad{background:var(--bad-soft);color:#991B1B;border-color:#F5C2BD}
.sc-ess{display:flex;align-items:center;gap:6px}
.essbar{flex:1;height:6px;background:#EEF0F3;border-radius:3px;overflow:hidden;min-width:40px}
.essbar .fill{height:100%;background:var(--accent);border-radius:3px}
.essn{font-size:.78rem;font-variant-numeric:tabular-nums;color:var(--ink2);min-width:28px;text-align:right}
.sc-err{white-space:normal}
.sc-more{padding:8px 12px 14px 12px;background:#FCFCFD;border-top:1px solid var(--line2)}
.sc-more .spec{margin-bottom:8px}
.rbox{margin:10px 0 6px}
.rhead{display:flex;align-items:center;gap:10px}
.keep-case{text-transform:none;letter-spacing:0}
.rcall{font-variant-ligatures:none;font-feature-settings:'liga' 0,'calt' 0;font-family:var(--mono);font-size:.74rem;background:#0F172A;color:#E2E8F0;border-radius:8px;padding:10px 12px;margin:4px 0;white-space:pre-wrap;word-break:break-word}
@container (max-width: 880px){   /* a narrow card (the assistant open, a small window): each row in three lines */
  .sc-head{display:none}
  .sc-grid{grid-template-columns:auto minmax(0,1fr) auto;grid-template-areas:"role name tag" "bar bar bar" "est ev ess";row-gap:6px}
  .sc-est{flex-direction:row;gap:6px;align-items:baseline}
}
.dec-list{list-style:none;padding:0;margin:14px 0 0;border-top:1px solid var(--line2)}
.dec-list li{padding:8px 0;border-bottom:1px solid var(--line2);font-size:.86rem}
.dec-list .dev{color:var(--warn);font-weight:600}
/* the data check before borrowing: covariates, then the outcome of the control arms */
.setup.one{grid-template-columns:1fr}
.dc-head{display:flex;gap:18px;align-items:flex-start;padding:18px 20px}
.dc-head h2{font-size:1.2rem;font-weight:600;margin:0 0 4px}
.dc-head p{margin:0;color:var(--ink2);font-size:.9rem}
.dc-head .btn2{margin-left:auto;flex:none}
.dc-head h2{margin:0}
/* results page without a primary analysis (Steve 2026-11-30) */
.rs-tiles{margin:0 0 12px}
.rs-tiles .v .d{font-size:.8rem;color:var(--muted);font-weight:400}
.rs-panel{margin-bottom:12px}
.rs-kick{font-size:.82rem;color:var(--muted);margin:0 0 4px}
.rs-sent{font-size:.95rem;font-weight:600;color:var(--ink);margin:0 0 10px}
.rs-r1,.rs-r3{display:grid;gap:10px;align-items:center;padding:6px 0;border-top:1px solid var(--line2);font-size:.85rem}
.rs-r1{grid-template-columns:130px minmax(0,1fr) 140px}
.rs-r3{grid-template-columns:130px minmax(0,1fr) 175px 56px}
.rs-hd{color:var(--muted);border-top:none;padding-top:0;font-size:.78rem}
.rs-ax{position:relative;height:14px}
.rs-ax span{position:absolute;transform:translateX(-50%);white-space:nowrap}
.rs-ax span:first-child{transform:none}
.rs-ax span:last-child{transform:translateX(-100%)}
.rs-pl{position:relative;height:16px}
.rs-pl .zn{position:absolute;left:0;top:-6px;bottom:-6px;background:var(--ok-soft)}
.rs-pl .z{position:absolute;top:-6px;bottom:-6px;border-left:1px dashed var(--muted)}
.rs-pl .ci{position:absolute;top:7px;height:2px;background:var(--muted)}
.rs-pl .pt{position:absolute;top:3px;width:10px;height:10px;border-radius:50%;margin-left:-5px;background:var(--ink)}
.rs-pl .pt.on{background:var(--ok)}
.rs-dl{height:34px}
.rs-dl .rs-dsvg{position:absolute;left:0;right:0;top:0;width:100%;height:32px;overflow:visible}
.rs-dl .rs-dsvg polygon{fill:var(--line2);stroke:var(--muted);stroke-width:1}
.rs-dl .ci{top:31px}
.rs-dl .pt{top:27px}
.rs-dl .z{top:0;bottom:0}
.rs-pl .z.acc{border-left-color:var(--accent)}
.rs-refs{height:30px}
.rs-legend{display:none;font-size:.78rem;margin-top:6px}
.rs-refs span{transform:translateX(-50%)!important;color:var(--ink2)}
.rs-refs span.acc{color:var(--accent)}
.rs-name{font-weight:500;color:var(--ink)}
.rs-val{color:var(--ink2);font-variant-numeric:tabular-nums}
.rs-row>summary{list-style:none;cursor:pointer}
.rs-row>summary::-webkit-details-marker{display:none}
.rs-row[open]>summary{background:var(--accent-soft)}
.rs-row>div{padding:8px 0 12px}
.rs-svg{display:block;max-width:100%;height:auto}
.rs-svg .t{font-size:13px;font-weight:500;fill:var(--ink)}
.rs-svg .ts{font-size:12px;fill:var(--ink2)}
.rs-svg .ref{stroke:var(--muted);stroke-dasharray:3 3}
.rs-svg .ref.acc{stroke:var(--accent)}
.rs-svg .dens{fill:var(--line2);stroke:var(--muted)}
.rs-svg .ci{stroke:var(--ink);stroke-width:2}
.rs-svg .pt{fill:var(--ink)}
.rs-chk{display:flex;gap:10px;align-items:baseline;font-size:.86rem;padding:4px 0}
.rs-tag{border-radius:8px;padding:1px 8px;white-space:nowrap;font-size:.8rem}
.rs-tag.fail{background:var(--bad-soft);color:var(--bad)}
.rs-tag.attn{background:var(--warn-soft);color:var(--warn)}
.rs-more{margin-top:8px}
.rs-more summary{cursor:pointer}
.rs-foot{display:flex;flex-wrap:wrap;gap:6px 14px;align-items:center;margin:4px 0 14px;font-size:.84rem}
.rs-foot .btn2{margin-left:auto}
@media (max-width:760px){
  .rs-r1{grid-template-columns:92px minmax(0,1fr) 104px}
  .rs-r3{grid-template-columns:92px minmax(0,1fr) 120px}
  .rs-r3>span:last-child{display:none}
  .rs-r1,.rs-r3{font-size:.78rem;gap:6px}
  .rs-refrow{display:none}
  .rs-legend{display:block}
}

.dc-sec{padding:16px 20px 18px;border-top:1px solid var(--line2)}
.dc-sec-h{display:flex;align-items:baseline;gap:10px;flex-wrap:wrap;margin-bottom:10px}
.dc-sec-h h3{font-size:1rem;font-weight:600;margin:0}
.dc-sec-h .sub{font-size:.8rem;color:var(--muted)}
.dc-big{font-size:1.05rem;font-weight:600;line-height:1.35;color:var(--ink)}
.dc-q{display:flex;align-items:center;gap:10px;flex-wrap:wrap;margin:14px 0 0;font-size:.86rem}
.dc-q .seg{margin-top:0}
.dc-note{font-size:.8rem;color:var(--muted);margin:8px 0 0;line-height:1.45}
.dc-next{display:flex;justify-content:flex-end;margin:0 0 16px}
.t2 td.smd-warn{color:var(--warn);font-weight:600} .t2 td.smd-bad{color:var(--bad);font-weight:600}
/* back to the data you were working on, from the start screen */
.resume-card{display:flex;align-items:center;gap:12px;flex-wrap:wrap;background:var(--accent-soft);border:1px solid var(--accent-line);border-radius:14px;padding:12px 16px;margin:0 0 22px}
.resume-card .rtext{flex:1;min-width:200px;font-size:.88rem;color:var(--ink2)}
.resume-card .rtext b{color:var(--ink)}
/* phones and narrow windows: one column in the order of the steps (questions, methods, results); the assistant covers
   the screen; every button stays reachable */
@media (max-width:760px){
  html,body{font-size:14px}
  .studio-header{height:auto;min-height:52px;flex-wrap:wrap;gap:6px 10px;padding:8px 12px}
  .brand{min-width:0}
  .brand-sub{display:none}
  .hdr-right{margin-left:auto;order:2}
  .hdr-data{order:3;flex:1 1 100%;min-width:0;gap:6px}
  .hdr-chip{max-width:none;min-width:0;flex:1 1 auto}
  .hdr-data .linkbtn{flex:none;white-space:nowrap;border:1px solid var(--accent-line);padding:5px 10px}
  .start{padding:20px 14px 90px}
  .start h1{font-size:1.4rem}
  .workspace{display:flex;flex-direction:column;min-height:0}
  .ws-main,.ws-main-inner{display:contents}
  #setup_bar,#stale_banner,#main_view{display:block}
  #setup_bar{order:1;padding:12px 12px 0}
  .ws-left{order:2;position:static;height:auto;border-right:none;border-top:1px solid var(--line);border-bottom:1px solid var(--line);margin-top:4px}
  .ws-left-scroll{overflow:visible;padding:12px 10px 8px}
  .ws-left-foot{position:sticky;bottom:0;z-index:6;box-shadow:0 -6px 16px rgba(20,33,61,.06)}
  #stale_banner{order:3;padding:12px 12px 0}
  #main_view{order:4;padding:12px 12px 120px;scroll-margin-top:110px;min-width:0}
  .setup,.setup.two{grid-template-columns:1fr}
  .kpis{grid-template-columns:repeat(2,minmax(0,1fr))}
  .kpis.res{grid-template-columns:1fr}
  .two-col{grid-template-columns:1fr}
  .ready{flex-direction:column;align-items:stretch}
  .workspace:has(.data-page) .ws-left{display:none}     /* on a phone the data check comes alone; the methods follow it */
  #decision_card{display:block;order:5;padding:0 12px 120px;min-width:0}
  .workspace:has(#decision_card .card2) #main_view{padding-bottom:4px}
  .sc-head{display:none}
  .sc-grid{grid-template-columns:auto minmax(0,1fr) auto;grid-template-areas:"role name tag" "bar bar bar" "est ev ess";row-gap:6px}
  .sc-est{flex-direction:row;gap:6px;align-items:baseline}
  .ck-list>li{grid-template-columns:1fr}
  .dc-head{flex-direction:column;align-items:stretch}
  .dc-head .btn2{margin-left:0;width:100%}
  .headline{flex-direction:column;padding:14px}
  .headline .big{font-size:1.05rem}
  .headline .act{margin-left:0;width:100%;align-items:stretch}
  .headline .act .btn2,.headline .act a.btn2{width:100%}
  .card2-b{overflow-x:auto}
  .card2-h{flex-wrap:wrap}
  .chat-fab{right:12px;bottom:92px;padding:10px 14px;font-size:.85rem}
  .chat-panel{top:0!important;left:0;right:0!important;bottom:0!important;width:auto!important;height:auto!important;border-radius:0;border:none;z-index:60}
  body.chat-open{overflow:hidden}
  body.chat-open .ws-main{padding-right:0}
}
/* the assistant's tidied table (2026-12-01) */
.tidy-wrap{overflow-x:auto;margin:8px 0;max-width:100%}
.tidy-table{border-collapse:collapse;font-size:.78rem}
.tidy-table th,.tidy-table td{border:1px solid var(--line);padding:3px 8px;white-space:nowrap;text-align:left}
.tidy-table th{background:var(--bg);font-weight:600}
/* start page (2026-12-01): upload first and large, examples a compact list */
.upload-hero{background:var(--panel);border:1px solid var(--line);border-radius:18px;padding:26px 28px}
.upload-hero h2{font-size:1.25rem;font-weight:600;margin:0 0 6px}
.upload-hero .up-lead{font-size:.92rem;color:var(--ink2);margin:0 0 16px}
.up-drop{border:2px dashed var(--accent-line);border-radius:14px;background:var(--accent-soft);padding:38px 20px;text-align:center;cursor:pointer;transition:border-color .12s}
.up-drop:hover{border-color:var(--accent)}
.up-icon{font-size:2rem;color:var(--accent);line-height:1;margin-bottom:10px}
.up-btn{font-size:1rem;padding:10px 22px}
.up-hint{font-size:.8rem;color:var(--muted);margin-top:10px}
.ex-list{background:var(--panel);border:1px solid var(--line);border-radius:18px;padding:22px 20px}
.ex-list h2{font-size:1.05rem;font-weight:600;margin:0 0 4px}
.ex-list .up-lead{font-size:.84rem;color:var(--muted);margin:0 0 12px}
.ex-ep{font-size:.7rem;letter-spacing:.08em;text-transform:uppercase;color:var(--muted);font-weight:600;margin:14px 0 6px}
.ex-row{background:var(--bg,#F6F7F9);border:1px solid var(--line);border-radius:10px;padding:8px 12px;margin-bottom:6px;cursor:pointer;transition:border-color .12s,box-shadow .12s}
.ex-row:hover{border-color:var(--accent-line);background:var(--panel);box-shadow:0 3px 10px rgba(20,33,61,.07)}
.ex-row .ex-title{font-size:.87rem;font-weight:600;line-height:1.3}
.ex-sub{display:flex;flex-wrap:wrap;gap:4px;margin-top:4px}
.ex-sub .chip.tag{background:var(--accent-soft,#E8EEF8);color:var(--accent,#1F4E9A);border-color:transparent}
.ex-size{font-size:.74rem;color:var(--muted)}
@media (max-width:1100px){.start-grid{grid-template-columns:1fr}}
@media (max-width:640px){.upload-hero{padding:18px 16px}.up-drop{padding:26px 12px}}
"""

STUDIO_JS = r"""
function studioSend(name, value){ if (window.Shiny && Shiny.setInputValue) { Shiny.setInputValue(name, value, {priority: 'event'}); } }
function studioNarrow(){ return window.matchMedia && window.matchMedia('(max-width: 760px)').matches; }
function studioToggleChat(){
  var p = document.getElementById('chat-panel'); if (!p) return;
  p.classList.toggle('open');
  var open = p.classList.contains('open');
  document.body.classList.toggle('chat-open', open);
  if (open) {
    if (studioNarrow()) studioOverlay('chat');   // on a phone the assistant covers the page: Back closes it
    setTimeout(function(){ var t = document.getElementById('chat_input'); if (t && !studioNarrow()) t.focus(); studioScrollChat(); }, 60);
  } else if (SN.closingByBack) { SN.closingByBack = false; } else { studioOverlayClosed('chat'); }
}
/* Back and forward. The page has two screens (choose data, workspace) and, in the workspace, a view (the comparison or
   one method). Every move the server makes is recorded in the browser history, so the browser's or the phone's Back
   button goes one step back instead of leaving the studio. An open dialog, or the assistant on a phone, is one more
   step: Back closes it first. */
var SN = {skip: 0, overlay: null, closingByBack: false, current: {screen: 'start', view: null}};
function studioHash(s){ return '#' + (s.screen !== 'workspace' ? 'start' : s.view === 'data' ? 'data' : (s.view && s.view !== 'compare' ? 'method/' + s.view : 'compare')); }
function studioScrollMain(){
  if (studioNarrow()) { var m = document.getElementById('main_view'); if (m) { m.scrollIntoView({block: 'start'}); return; } }
  window.scrollTo(0, 0);
}
function studioPush(s){
  var next = {screen: s.screen || 'start', view: s.view || null};
  var same = SN.current.screen === next.screen && SN.current.view === next.view;
  SN.current = next;
  if (s.replace) { history.replaceState(next, '', studioHash(next)); SN.overlay = null; }
  else if (SN.overlay) {               // a dialog led to this move: its step becomes the move, or goes if nothing moved
    SN.overlay = null;
    if (same) { SN.skip++; history.back(); } else { history.replaceState(next, '', studioHash(next)); }
  }
  else if (!same) { history.pushState(next, '', studioHash(next)); }
  if (s.scroll) {   // once the page has drawn what came with this move (the list above the results grows after a run)
    var done = false, go = function(){ if (!done) { done = true; studioScrollWhenFree(0); } };
    if (window.jQuery) jQuery(document).one('shiny:idle', function(){ setTimeout(go, 80); });
    setTimeout(go, 1500);
  }
}
function studioScrollWhenFree(tries){   // after a dialog has closed (the page cannot scroll while one is open)
  if (document.body.classList.contains('modal-open') && tries < 30) { setTimeout(function(){ studioScrollWhenFree(tries + 1); }, 100); return; }
  setTimeout(studioScrollMain, 60);
}
function studioOverlay(kind){
  if (SN.overlay) return;
  SN.overlay = kind;
  history.pushState({screen: SN.current.screen, view: SN.current.view, overlay: kind}, '', location.hash);
}
function studioOverlayClosed(kind){   // closed with its own button: drop its history step without moving
  if (SN.overlay === kind) { SN.overlay = null; SN.skip++; history.back(); }
}
window.addEventListener('popstate', function(e){
  if (SN.skip > 0) { SN.skip--; return; }
  var hadOverlay = SN.overlay; SN.overlay = null;
  var modal = document.querySelector('.modal.show');
  var chat = document.getElementById('chat-panel');
  var chatOpen = chat && chat.classList.contains('open') && studioNarrow();
  if (modal || chatOpen) {
    if (modal && window.jQuery) { SN.closingByBack = true; jQuery(modal).modal('hide'); }
    if (chatOpen) { SN.closingByBack = true; studioToggleChat(); }
    if (!hadOverlay) history.pushState(SN.current, '', studioHash(SN.current));   // Back only closed it: stay where we are
    return;
  }
  var s = e.state || {screen: 'start', view: null};
  SN.current = {screen: s.screen || 'start', view: s.view || null};
  studioSend('nav_pop', {screen: SN.current.screen, view: SN.current.view, t: Date.now()});
  setTimeout(studioScrollMain, 120);
});
function studioOpenRow(cfg){   /* a check's link: open that analysis's row and bring it into sight */
  var d = document.getElementById('sc-' + cfg); if (!d) return;
  d.open = true; d.scrollIntoView({block: 'center'}); d.classList.add('flash'); setTimeout(function(){ d.classList.remove('flash'); }, 1400);
}
function studioCopy(btn){   /* copy an R call; where the clipboard is not allowed, select the text instead */
  var box = btn.closest('.rbox'); var pre = box && box.querySelector('pre'); if (!pre) return;
  var select = function(){ var r = document.createRange(); r.selectNodeContents(pre); var s = window.getSelection(); s.removeAllRanges(); s.addRange(r);
                           btn.textContent = 'Selected: copy it with Ctrl/Cmd+C'; };
  if (navigator.clipboard && window.isSecureContext) {
    navigator.clipboard.writeText(pre.innerText).then(function(){ btn.textContent = 'Copied'; setTimeout(function(){ btn.textContent = 'Copy'; }, 1500); }, select);
  } else { select(); }
}
function studioOpenChat(){ var p = document.getElementById('chat-panel'); if (p && !p.classList.contains('open')) studioToggleChat(); }
function studioScrollChat(){ var l = document.getElementById('chat-log-box'); if (l) l.scrollTop = l.scrollHeight; }
function studioAsk(text){ studioOpenChat(); studioSend('chat_quick', text); }
document.addEventListener('keydown', function(e){
  if (e.target && e.target.id === 'chat_input' && e.key === 'Enter' && !e.shiftKey) { e.preventDefault(); var b = document.getElementById('chat_send'); if (b) b.click(); }
});
window.addEventListener('load', function(){
  history.replaceState(SN.current, '', studioHash(SN.current));
  if (window.jQuery) {
    jQuery(document).on('shiny:value', function(e){ if (e.name === 'chat_log') setTimeout(studioScrollChat, 40); });
    jQuery(document).on('shown.bs.modal', function(){ studioOverlay('modal'); });
    jQuery(document).on('hidden.bs.modal', function(){
      studioSend('modal_closed', Date.now());     // a table still waiting for the assistant is dropped
      if (SN.closingByBack) { SN.closingByBack = false; return; }
      studioOverlayClosed('modal');
    });
  }
  if (window.Shiny && Shiny.addCustomMessageHandler) Shiny.addCustomMessageHandler('studio_nav', studioPush);
});
"""
