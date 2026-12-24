/* Atlas cerebral 3D — uso sem internet. GNU GPL v3.
   Página e textos: rede primeiro (até 4 s), cache como reserva; quem está conectado sempre vê a versão nova.
   Dados e bibliotecas: cache primeiro. AO MUDAR algum .bin ou vendor/, troque o número em DADOS. */
const PAGINA='pagina-1',DADOS='dados-1',FONTES='fontes-1';
const CASCA=['./','textos.js','manifest.webmanifest','icones/icone.svg','icones/icone-48.png','icones/icone-192.png','icones/icone-180.png'];
const FIXOS=['vendor/three.min.js','vendor/OrbitControls.js','cortex-5.bin','profundas.bin'],DETALHE='cortex-6.bin';

self.addEventListener('install',e=>e.waitUntil(Promise.all([caches.open(PAGINA).then(c=>c.addAll(CASCA)),caches.open(DADOS).then(c=>c.addAll(FIXOS))]).then(()=>self.skipWaiting())));
/* apaga só caches deste atlas: outros projetos do mesmo domínio github.io dividem o armazenamento */
self.addEventListener('activate',e=>e.waitUntil(caches.keys().then(k=>Promise.all(k.filter(n=>/^(pagina|dados|fontes)-\d+$/.test(n)&&![PAGINA,DADOS,FONTES].includes(n)).map(n=>caches.delete(n)))).then(()=>self.clients.claim())));
self.addEventListener('message',e=>{if(e.data==='malha-detalhada')e.waitUntil(caches.open(DADOS).then(async c=>{if(!await c.match(DETALHE))await c.add(DETALHE)}).catch(()=>{}))});

async function redePrimeiro(req,chave){const c=await caches.open(PAGINA);
  const rede=fetch(req,{cache:'no-cache'}).then(r=>{if(r.ok)c.put(chave,r.clone());return r});
  const salvo=await c.match(chave);if(!salvo)return rede;
  rede.catch(()=>{});
  return Promise.race([rede.catch(()=>salvo),new Promise(ok=>setTimeout(()=>ok(salvo),4000))])}
async function cachePrimeiro(req,nome){const c=await caches.open(nome),s=await c.match(req);if(s)return s;
  const r=await fetch(req);if(r.ok||r.type==='opaque')c.put(req,r.clone());return r}

self.addEventListener('fetch',e=>{const req=e.request,u=new URL(req.url);if(req.method!=='GET')return;
  if(/^fonts\.(googleapis|gstatic)\.com$/.test(u.host)){e.respondWith(cachePrimeiro(req,FONTES));return}
  if(u.origin!==location.origin)return;
  const base=new URL('./',self.registration.scope).pathname,p=u.pathname.slice(base.length);
  if(req.mode==='navigate'&&(p===''||p==='index.html')){e.respondWith(redePrimeiro(base,'./'));return}
  if(FIXOS.includes(p)||p===DETALHE){e.respondWith(cachePrimeiro(p,DADOS));return}
  if(CASCA.includes(p))e.respondWith(redePrimeiro(p,p))});
