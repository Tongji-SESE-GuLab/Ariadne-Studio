// Offscreen WebKit regression test for the menu adapter and the embedded UI.
// Reads the private local test endpoint on stdin. No access to desktop windows.
#import "../platform/macos/Studio.m"
bool ariadne_open_files(const char *json) { return false; }

static void fail(NSString *message) {
    fprintf(stderr,"%s\n",message.UTF8String);
    exit(1);
}

@interface Fixture: Studio
@property NSURL *directory;
@end

@implementation Fixture
-(void)applicationDidFinishLaunching:(NSNotification*)note {
    NSRect frame=NSMakeRect(0,0,1350,870);
    self.window=[[NSWindow alloc]initWithContentRect:frame styleMask:NSWindowStyleMaskBorderless backing:NSBackingStoreBuffered defer:NO];
    WKWebViewConfiguration *cfg=[WKWebViewConfiguration new];
    cfg.websiteDataStore=WKWebsiteDataStore.nonPersistentDataStore;
    WKUserScript *trace=[[WKUserScript alloc] initWithSource:@"window.errors=[];window.addEventListener('error',e=>errors.push(String(e.message)));window.addEventListener('unhandledrejection',e=>errors.push(String(e.reason)))" injectionTime:WKUserScriptInjectionTimeAtDocumentStart forMainFrameOnly:YES];
    [cfg.userContentController addUserScript:trace];
    self.view=[[WKWebView alloc]initWithFrame:frame configuration:cfg];
    self.view.navigationDelegate=self;self.view.UIDelegate=self;
    self.window.contentView=self.view;
    [self.view loadRequest:[NSURLRequest requestWithURL:self.url]];
    dispatch_after(dispatch_time(DISPATCH_TIME_NOW,30*NSEC_PER_SEC),dispatch_get_main_queue(),^{fail(@"WebKit test timed out");});
}
-(void)verify:(NSString*)test result:(void(^)(id))callback {
    [self.view callAsyncJavaScript:test arguments:@{} inFrame:nil inContentWorld:WKContentWorld.pageWorld completionHandler:^(id result,NSError *error){
        if(error)fail(error.description);
        callback(result);
    }];
}
-(void)capture:(NSString*)file then:(void(^)(void))callback {
    WKSnapshotConfiguration *config=[WKSnapshotConfiguration new];
    config.snapshotWidth=@650;
    [self.view takeSnapshotWithConfiguration:config completionHandler:^(NSImage *image,NSError *error){
        if(error||!image)fail(error.description);
        NSBitmapImageRep *bitmap=[NSBitmapImageRep imageRepWithData:image.TIFFRepresentation];
        NSData *png=[bitmap representationUsingType:NSBitmapImageFileTypePNG properties:@{}];
        if(![png writeToURL:[self.directory URLByAppendingPathComponent:file] atomically:YES])fail(@"Cannot store screenshot");
        callback();
    }];
}
-(void)webView:(WKWebView*)view didFinishNavigation:(WKNavigation*)nav {
    self.ready=YES;
    [self verify:
        @"for(let n=0;n<100&&!document.querySelector('#curtain').hidden;n++)await new Promise(r=>setTimeout(r,70));"
         "const c=document.querySelector('#curtain'),m=document.querySelector('#canvas-wrap canvas'),p=document.createElement('canvas');"
         "p.width=300;p.height=200;const ctx=p.getContext('2d');"
         "function count(){ctx.clearRect(0,0,300,200);ctx.drawImage(m,0,0,300,200);let pixels=ctx.getImageData(0,0,300,200).data;return pixels.filter((v,i)=>i%4===3&&v>40).length}"
         "const initial=count();await new Promise(r=>setTimeout(r,80));const final=count();"
         "const quality=()=>[...document.querySelectorAll('#ref-quality .qcell strong')].map(x=>x.textContent);"
         "if(document.querySelector('#file').textContent.trim()==='Co110.res'){"
         "for(let n=0;n<60&&quality()[3]!=='0.0290';n++)await new Promise(r=>setTimeout(r,50));"
         "if(quality().length!==9||quality()[3]!=='0.0290'||quality()[6]!=='+0.635'||quality()[7]!=='-0.377')throw Error('Summary '+quality().join('/'));"
         "const click=a=>document.querySelector('[data-do=\\\"'+a+'\\\"]').click();"
         "const waitFor=async f=>{for(let i=0;i<120&&!f();i++)await new Promise(r=>setTimeout(r,25));if(!f())throw Error('Missing data in WebKit result window')};"
         "click('quality-tab:shells');await waitFor(()=>document.querySelectorAll('.q-shell tbody tr').length===11);"
         "click('quality-tab:groups');await waitFor(()=>document.querySelectorAll('.q-orbits tbody tr').length===12);"
         "click('quality-orbit:0');await waitFor(()=>document.querySelectorAll('.data-list tbody tr').length===4);"
         "document.querySelector('#dialog').close();"
         "const qs=s=>document.querySelector(s);"
         "const wait=async (f,name)=>{for(let n=0;n<180&&!f();n++)await new Promise(r=>setTimeout(r,50));if(!f())throw Error(name+' '+qs('#toast').innerText+' '+qs('#dialog-title').innerText)};"
         "qs('#command').value='refine Rust 6';qs('#line').requestSubmit();"
         "await wait(()=>qs('#dialog[open] .q-job .q-peak'),'Refinement');"
         "const peak=qs('.q-job .q-peak strong').textContent;"
         "if(!peak.startsWith('+0.68')||qs('.q-job .q-r_int strong').textContent!=='0.0290')throw Error('Candidate metrics: '+peak);"
         "click('candidate-stats:parameters');await wait(()=>qs('#dialog .fit-moves tbody'),'Independent parameter list');"
         "if(qs('.fit-terms tbody').rows.length!==2||qs('.fit-moves tbody').rows.length!==300)throw Error('Parameter basis');"
         "qs('#param-filter').value='C11.';qs('#param-filter').dispatchEvent(new Event('input',{bubbles:true}));"
         "if(qs('.fit-moves tbody').rows.length!==9)throw Error('C11 parameter count');"
         "click('candidate-back');await wait(()=>qs('#dialog .q-job .q-gof'),'Return from parameters');"
         "qs('.q-job .q-gof').click();await wait(()=>qs('#cycle-body .cycle-rows'),'Convergence');"
         "const sequence=qs('.cycle-rows tbody').rows;if(sequence.length<3||sequence[0].cells[0].innerText!=='初始')throw Error('Unexpected steps');"
         "qs('#cycle-metric').value='shift';qs('#cycle-metric').dispatchEvent(new Event('change',{bubbles:true}));"
         "await wait(()=>qs('.cycle-graph svg')?.getAttribute('aria-label').includes('位移'),'Shift chart');"
         "qs('.cycle-graph .trend-dot .target').dispatchEvent(new MouseEvent('click',{bubbles:true}));await wait(()=>qs('.cycle-rows tr.sel button')?.innerText==='第 1 步','Step details');"
         "click('candidate-back');await wait(()=>qs('#dialog .q-job .q-gof'),'Return from convergence');"
         "qs('.q-job .q-wr2').click();await wait(()=>qs('#dv-chart'),'Fitted residuals');"
         "if(qs('.dv-table tbody tr button').innerText.trim().split(/\\s+/).join(' ')!=='1 4 6')throw Error('Unexpected residual ranking');"
         "qs('.dv-table tbody tr button').click();await wait(()=>qs('#dialog-title').innerText.startsWith('反射 1 4 6'),'Observation 1 4 6');"
         "if(!qs('#dialog-body').innerText.includes('6027')||qs('.dv-stage'))throw Error('Fitted observations');"
         "click('deviation:listback');await wait(()=>qs('#dv-chart'),'Return to deviations');"
         "click('deviation:back');await wait(()=>qs('#dialog .q-sheet'),'Candidate quality');"
         "click('candidate-back');await wait(()=>qs('#dialog .q-job .q-peak'),'Return to candidate');"
         "qs('.q-job .q-r_int').click();await wait(()=>qs('#dialog[open] .q-orbits'),'Rint groups');"
         "click('quality-orbit:0');await wait(()=>qs('#dialog[open] .data-list'),'Job observations');"
         "if(qs('#dialog .data-list tbody').rows.length!==4||qs('#dialog .data-list tr[data-do]'))throw Error('Candidate table');"
         "click('quality-tab:groups');await wait(()=>qs('#dialog[open] .q-orbits'),'Return to Rint');"
         "click('candidate-back');await wait(()=>qs('#dialog[open] .q-job .q-hole'),'Return to job');"
         "qs('.q-job .q-hole').click();await wait(()=>qs('#candidate-level')&&qs('.candidate-site.active'),'Min hole preview');"
         "if(!qs('.candidate-site.active').innerText.includes('S21'))throw Error(qs('.candidate-site.active').innerText);"
         "qs('#inspector .q-peak').click();await wait(()=>qs('.candidate-site.active')?.innerText.includes('C11'),'Max peak preview');"
         "click('return-preview');await wait(()=>qs('#dialog[open] .q-job .q-peak'),'Return from preview');"
         "click('apply-job');await wait(()=>quality()[6]===peak&&qs('#ref-quality .q-r_int'),'Review applied model');"
         "click('fit-history');await wait(()=>qs('#dialog[open] .trend-rows'),'Refinement history');"
         "if(qs('.trend-rows tbody').rows.length!==2)throw Error('Wrong refinement count');"
         "click('fit-parameters');await wait(()=>qs('#param-count')?.innerText==='300 / 300','Historic parameters');"
         "click('fit-return');await wait(()=>qs('.trend-info'),'Return from parameter history');"
         "click('fit-cycles');await wait(()=>qs('.cycle-rows tr.sel'),'Historic convergence');"
         "if(qs('.cycle-rows tbody').rows.length!==sequence.length)throw Error('Step count changed');"
         "click('fit-return');await wait(()=>qs('.trend-info'),'Return to history');"
         "qs('#dialog').close();}"
         "return {loaded:c.hidden,visibility:document.visibilityState,initial,final,width:m.width,height:m.height,message:c.textContent,errors,canvas:document.querySelectorAll('#canvas-wrap canvas').length,"
         " quality:quality(),style:document.querySelector('button.style')?.textContent,file:document.querySelector('#file').textContent}"
        result:^(NSDictionary *r){
            NSLog(@"WebKit state %@",r);
            if(![r[@"loaded"] boolValue]||[r[@"errors"] count]||[r[@"canvas"] intValue]<1||[r[@"final"] intValue]<50)fail(@"Unexpected WebKit bootstrap");
            [self capture:@"mac-initial.png" then:^{
                [self send:@"command-guide"];
                [self verify:@"const q=document.querySelector('#guide-search');q.value='键长';q.dispatchEvent(new Event('input',{bubbles:true}));return document.querySelector('#book-detail').innerText" result:^(NSString *r){
                    if(![r.uppercaseString containsString:@"DFIX"])fail(r);
                    [self capture:@"mac-guide.png" then:^{
                        [self verify:@"document.querySelector('[data-guide=insert]').click();return {input:document.querySelector('#command').value,errors}" result:^(NSDictionary *r){
                            NSLog(@"Command insertion %@",r);
                            if(![r[@"input"] containsString:@"DFIX"]||[r[@"errors"] count])fail(@"Unexpected command");
                            [self send:@"adp-table"];
                            [self verify:@"await new Promise(r=>setTimeout(r,300));return {dialog:document.querySelector('#dialog-title').innerText,rows:document.querySelectorAll('#dialog table tbody tr').length,errors}" result:^(NSDictionary *r){
                                NSLog(@"ADP table %@",r);
                                if([r[@"rows"] intValue]==0||[r[@"errors"] count])fail(@"Unexpected ADP table");
                                [self capture:@"mac-adp.png" then:^{exit(0);}];
                            }];
                        }];
                    }];
                }];
            }];
        }];
}
@end
int main(int argc,const char **argv) {
    @autoreleasepool{
        if(argc!=2)return 1;
        [NSApplication sharedApplication];
        [NSApp setActivationPolicy:NSApplicationActivationPolicyProhibited];
        Fixture *test=[Fixture new];owner=test;
        test.directory=[NSURL fileURLWithPath:[NSString stringWithUTF8String:argv[1]] isDirectory:YES];
        char url[512];
        if(!fgets(url,sizeof(url),stdin))return 1;
        url[strcspn(url,"\r\n")]='\0';
        owner.url=[NSURL URLWithString:[NSString stringWithUTF8String:url]];
        NSApp.delegate=test;
        [NSApp run];
    }
    return 0;
}
