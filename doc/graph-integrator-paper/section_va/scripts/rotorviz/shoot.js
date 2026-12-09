const {chromium}=require('playwright');
(async()=>{const b=await chromium.launch({executablePath:process.env.CHROME||undefined,args:['--allow-file-access-from-files','--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
const p=await b.newPage({viewport:{width:+process.argv[3]||1200,height:+process.argv[4]||900}});
p.on('console',m=>console.log('console:',m.text())); p.on('pageerror',e=>console.log('err:',e.message));
await p.goto('file://'+__dirname+'/render.html?'+process.argv[2]);
await p.waitForFunction(()=>document.title==='done',null,{timeout:120000});
await p.screenshot({path:process.argv[5]});await b.close();})();
