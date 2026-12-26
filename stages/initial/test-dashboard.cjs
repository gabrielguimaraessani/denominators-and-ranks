// Test the offline explorer with simulated page elements and Node.js standard modules.
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict');
const read=name=>fs.readFileSync(__dirname+'/'+name,'utf8');
const html=read('explorer.html');
function element(){
 return {children:[],style:{},value:0,appendChild(x){this.children.push(x)},setAttribute(k,v){this[k]=v}};
}
const fields=Object.fromEntries([...html.matchAll(/\bid=([a-z0-9]+)/g)].map(x=>[x[1],element()]));
fields.bound.value=40;
const document={getElementById:id=>fields[id],createElement:element};
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document});
const csv=name=>read('data/'+name+'.csv').trim().split(/\r?\n/).slice(1).map(x=>x.split(','));
assert.equal(fields.grid.children.length,500);
const pts=csv('points').map(a=>a.map(Number)).filter(a=>a[6]===1);
const prime=csv('primes');
for(let B=1;B<=40;B++){
 fields.bound.value=B;
 fields.bound.oninput();
 const r=Array(501).fill(0);
 for(const [t,c,b] of pts) if(b<=B)r[t]++;
 assert.equal(fields.n2.textContent,r.filter(n=>n>=2).length);
 assert.equal(fields.n3.textContent,r.filter(n=>n>=3).length);
 assert.equal(fields.exact.textContent,prime.filter(a=>r[a[0]]===Number(a[3])).length);
 assert.ok(fields.grid.children.every((node,i)=>node.className==='r'+r[i+1]));
}
assert.equal(fields.exact.textContent,47);
assert.equal(fields.n2.textContent,25);
assert.equal(fields.n3.textContent,2);
assert.ok(html.includes('href="../../data/results.csv"'));
const latest=read('../../data/results.csv').trim().split(/\r?\n/);
const rankField=latest.shift().split(',').indexOf('rank_exact');
assert.equal(latest.length,164);
assert.equal(latest.filter(row=>row.split(',')[rankField]==='1').length,123);
for(let t=1;t<=500;t++){
 fields.grid.children[t-1].onclick();
 assert.equal(fields.t.value,t);
 assert.equal(fields.points.innerHTML.split('class=pt').length-1,pts.filter(a=>a[0]===t).length);
}
fields.examples.children[1].onclick();
assert.equal(fields.rank.textContent,'Exact rank 2');
assert.ok(fields.points.innerHTML.includes("5539/414"));
fields.bound.value=8; fields.bound.oninput();
assert.equal(fields.rank.textContent,'Rank between 1 and 2');
assert.ok(!fields.points.innerHTML.includes("5539/414"));
fields.t.onchange({target:{value:40}});
fields.bound.value=6; fields.bound.oninput();
assert.equal(fields.points.innerHTML.split('class=pt').length-1,2);
fields.bound.value=7; fields.bound.oninput();
assert.equal(fields.points.innerHTML.split('class=pt').length-1,3);
console.log('OK. Checked all 40 search bounds, 500 curve selections, two examples and the latest rank count.');
