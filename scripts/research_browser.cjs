// Run from the repository root after npm ci in web/. Use a fresh anonymous browser.
const {chromium} = require('../web/node_modules/playwright-core');
const fs = require('node:fs');
const doc = fs.readFileSync('docs/research/DOSSIER_OmicsFlow.md','utf8');
const urls = new Set([...doc.matchAll(/^> URL: (https:\/\/reddit\.sentinel-team\.org\/subreddits\/bioinformatics\/snapshots\/[\dTZA-F.%-]+) /gm)].map(m=>m[1]));
if (!urls.size) throw Error('No Reddit snapshots parsed');
fs.mkdirSync('.cache/qv',{recursive:true});
(async()=>{
  const browser = await chromium.launch({channel:'chrome'});
  try {
    const page = await browser.newPage();
    for (const url of urls) {
      const file = '.cache/qv/'+url.split('/').pop();
      fs.rmSync(file,{force:true});
      try {
        const response = await page.goto(url,{waitUntil:'domcontentloaded'});
        if (!response.ok()) throw Error('HTTP '+response.status());
        await page.waitForFunction(()=>document.body.innerText.length>2500);
        const text = await page.locator('body').innerText();
        fs.writeFileSync(file,text);
        console.log(response.status(),text.length,url);
      } catch(e) {
        console.error('NEEDS_BROWSER',url,e.message);
        process.exitCode=1;
      }
    }
  } finally { await browser.close(); }
})();
