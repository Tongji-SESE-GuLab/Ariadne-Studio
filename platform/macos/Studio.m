// Platform adapter for the Rust executable. AppKit owns menus, file panels,
// window life cycle and a single WebKit view. All model operations use Rust.
#import <Cocoa/Cocoa.h>
#import <WebKit/WebKit.h>

extern bool ariadne_open_files(const char *json);
static NSString *const name = @"Ariadne Studio";
@interface Studio : NSObject <NSApplicationDelegate,NSWindowDelegate,WKNavigationDelegate,WKUIDelegate,WKDownloadDelegate>
@property NSWindow *window;
@property WKWebView *view;
@property NSURL *url;
@property BOOL ready;
@property BOOL finished;
@property NSMapTable<WKDownload*,NSArray<NSURL*>*> *downloads;
@end
static Studio *owner;

static void issue(NSString *message) {
    NSAlert *alert = [NSAlert new];
    alert.messageText = name;
    alert.informativeText = message;
    [alert addButtonWithTitle:@"好"];
    [alert runModal];
}
static NSMenu *submenu(NSMenu *bar, NSString *label) {
    NSMenuItem *item=[bar addItemWithTitle:label action:nil keyEquivalent:@""];
    NSMenu *menu=[[NSMenu alloc] initWithTitle:label];
    item.submenu=menu;
    return menu;
}
@implementation Studio
-(void)add:(NSString*)title to:(NSMenu*)menu key:(NSString*)key task:(NSString*)task {
    NSMenuItem *entry=[menu addItemWithTitle:title action:@selector(action:) keyEquivalent:key];
    entry.target=self;entry.representedObject=task;
}
-(void)menus {
    NSMenu *bar=[NSMenu new],*app=submenu(bar,name);
    [self add:@"关于 Ariadne Studio" to:app key:@"" task:@"about"];
    [self add:@"设置…" to:app key:@"," task:@"settings"];
    [app addItem:[NSMenuItem separatorItem]];
    [app addItemWithTitle:@"隐藏 Ariadne Studio" action:@selector(hide:) keyEquivalent:@"h"];
    [app addItemWithTitle:@"退出 Ariadne Studio" action:@selector(terminate:) keyEquivalent:@"q"];
    NSMenu *file=submenu(bar,@"文件");
    [self add:@"新建晶体…" to:file key:@"n" task:@"new"];
    NSMenuItem *open=[file addItemWithTitle:@"打开…" action:@selector(choose:) keyEquivalent:@"o"];
    open.target=self;
    [self add:@"附加实验数据…" to:file key:@"O" task:@"attach"];
    [self add:@"编辑结构文件…" to:file key:@"e" task:@"editor"];
    [file addItem:[NSMenuItem separatorItem]];
    [self add:@"保存本机版本" to:file key:@"s" task:@"save"];
    [self add:@"另存为…" to:file key:@"S" task:@"save-as"];
    [self add:@"浏览存档…" to:file key:@"" task:@"snapshots"];
    [self add:@"导出…" to:file key:@"E" task:@"export"];
    [self add:@"归档检查…" to:file key:@"" task:@"publication"];
    [file addItem:[NSMenuItem separatorItem]];
    [file addItemWithTitle:@"关闭窗口" action:@selector(performClose:) keyEquivalent:@"w"];
    NSMenu *edit=submenu(bar,@"编辑");
    [self add:@"撤销" to:edit key:@"z" task:@"cmd:undo"];
    [self add:@"重做" to:edit key:@"Z" task:@"cmd:redo"];
    [edit addItem:[NSMenuItem separatorItem]];
    [edit addItemWithTitle:@"剪切" action:@selector(cut:) keyEquivalent:@"x"];
    [edit addItemWithTitle:@"拷贝" action:@selector(copy:) keyEquivalent:@"c"];
    [edit addItemWithTitle:@"粘贴" action:@selector(paste:) keyEquivalent:@"v"];
    [self add:@"全选" to:edit key:@"a" task:@"cmd:sel all"];
    [self add:@"查找原子…" to:edit key:@"f" task:@"site-table"];
    NSMenu *model=submenu(bar,@"晶体");
    [self add:@"命令面板" to:model key:@"k" task:@"palette"];
    [self add:@"指令速查" to:model key:@"/" task:@"command-guide"];
    [model addItem:[NSMenuItem separatorItem]];
    [self add:@"解结构" to:model key:@"" task:@"panel:solve"];
    [self add:@"精修设置" to:model key:@"" task:@"panel:refine"];
    [self add:@"运行精修" to:model key:@"\r" task:@"run:refine"];
    [self add:@"检查模型" to:model key:@"" task:@"panel:check"];
    [self add:@"ADP 表" to:model key:@"" task:@"adp-table"];
    NSMenu *view=submenu(bar,@"窗口");
    [view addItemWithTitle:@"最小化" action:@selector(performMiniaturize:) keyEquivalent:@"m"];
    [view addItemWithTitle:@"缩放" action:@selector(performZoom:) keyEquivalent:@""];
    [view addItemWithTitle:@"进入全屏幕" action:@selector(toggleFullScreen:) keyEquivalent:@"f"].keyEquivalentModifierMask=NSEventModifierFlagCommand|NSEventModifierFlagControl;
    [self add:@"在浏览器打开当前项目" to:view key:@"" task:@"browser"];
    NSApp.windowsMenu=view;
    NSApp.mainMenu=bar;
}
-(void)send:(NSString*)task {
    if([task isEqualToString:@"browser"]){[[NSWorkspace sharedWorkspace] openURL:self.url];return;}
    if(!self.ready)return;
    [self.view callAsyncJavaScript:@"window.dispatchEvent(new CustomEvent('studio-menu',{detail:task}));"
                         arguments:@{@"task":task} inFrame:nil inContentWorld:WKContentWorld.pageWorld completionHandler:nil];
}
-(void)action:(NSMenuItem*)sender { [self send:sender.representedObject]; }
-(void)choose:(id)sender {
    NSOpenPanel *panel=[NSOpenPanel openPanel];
    panel.allowsMultipleSelection=YES; panel.canChooseDirectories=NO;
    [panel beginSheetModalForWindow:self.window completionHandler:^(NSModalResponse state){
        if(state==NSModalResponseOK)[self openURLs:panel.URLs];
    }];
}
-(void)openURLs:(NSArray<NSURL*>*)urls {
    NSMutableArray *files=[NSMutableArray new];
    for(NSURL *url in urls)if(url.isFileURL&&url.path)[files addObject:url.path];
    if(files.count==0)return;
    NSData *data=[NSJSONSerialization dataWithJSONObject:files options:0 error:NULL];
    NSString *json=[[NSString alloc] initWithData:data encoding:NSUTF8StringEncoding];
    if(!json||!ariadne_open_files(json.UTF8String))issue(@"无法发送文件列表，请重新打开。");
    [self.window makeKeyAndOrderFront:nil];
}
-(void)application:(NSApplication *)app openURLs:(NSArray<NSURL *> *)urls { [self openURLs:urls]; }
-(void)applicationDidFinishLaunching:(NSNotification*)note {
    [self menus];
    self.downloads=[NSMapTable strongToStrongObjectsMapTable];
    NSRect screen=NSScreen.mainScreen.visibleFrame;
    NSRect frame=NSMakeRect(0,0,MIN(NSWidth(screen)-40,1480),MIN(NSHeight(screen)-70,960));
    self.window=[[NSWindow alloc] initWithContentRect:frame styleMask:NSWindowStyleMaskTitled|NSWindowStyleMaskClosable|NSWindowStyleMaskResizable|NSWindowStyleMaskMiniaturizable backing:NSBackingStoreBuffered defer:NO];
    self.window.title=name;self.window.delegate=self;self.window.releasedWhenClosed=NO;
    self.window.minSize=NSMakeSize(600,480);
    self.window.titlebarAppearsTransparent=YES;
    self.window.backgroundColor=[NSColor colorWithRed:.966 green:.973 blue:.973 alpha:1.];
    [self.window center];[self.window setFrameAutosaveName:@"AriadneMainView"];
    WKWebViewConfiguration *cfg=[WKWebViewConfiguration new];
    cfg.websiteDataStore=WKWebsiteDataStore.nonPersistentDataStore;
    self.view=[[WKWebView alloc]initWithFrame:frame configuration:cfg];
    self.view.navigationDelegate=self;self.view.UIDelegate=self;
    self.view.allowsBackForwardNavigationGestures=NO;
    self.window.contentView=self.view;
    [self.window makeFirstResponder:self.view];
    [self.window makeKeyAndOrderFront:nil];[NSApp activate];
    [self.view loadRequest:[NSURLRequest requestWithURL:self.url]];
}
-(BOOL)applicationShouldHandleReopen:(NSApplication*)sender hasVisibleWindows:(BOOL)visible {
    [self.window deminiaturize:nil];[self.window makeKeyAndOrderFront:nil];return YES;
}
-(NSApplicationTerminateReply)applicationShouldTerminate:(NSApplication*)app {
    if(self.finished||!self.ready)return NSTerminateNow;
    [self.window makeKeyAndOrderFront:nil];
    [self send:@"quit"];return NSTerminateCancel;
}
-(BOOL)windowShouldClose:(NSWindow*)window {
    [NSApp terminate:nil];return NO;
}
-(void)webView:(WKWebView*)webView didFinishNavigation:(WKNavigation*)nav { self.ready=YES; }
-(void)webViewWebContentProcessDidTerminate:(WKWebView*)webView {
    self.ready=NO;[webView loadRequest:[NSURLRequest requestWithURL:self.url]];
}
-(void)webView:(WKWebView*)webView decidePolicyForNavigationAction:(WKNavigationAction*)action decisionHandler:(void(^)(WKNavigationActionPolicy))decision {
    NSURL *url=action.request.URL;
    if([url.scheme isEqual:@"blob"]&&action.shouldPerformDownload){decision(WKNavigationActionPolicyDownload);return;}
    BOOL own=[url.host isEqual:self.url.host]&&[url.scheme isEqual:self.url.scheme]&&[url.port isEqual:self.url.port];
    decision(own?WKNavigationActionPolicyAllow:WKNavigationActionPolicyCancel);
}
-(void)webView:(WKWebView*)webView runOpenPanelWithParameters:(WKOpenPanelParameters*)p initiatedByFrame:(WKFrameInfo*)f completionHandler:(void(^)(NSArray<NSURL*>*))handler {
    NSOpenPanel *panel=[NSOpenPanel openPanel];
    panel.canChooseDirectories=NO;panel.allowsMultipleSelection=p.allowsMultipleSelection;
    [panel beginSheetModalForWindow:self.window completionHandler:^(NSModalResponse state){
        handler(state==NSModalResponseOK?panel.URLs:nil);
    }];
}
-(void)webView:(WKWebView*)webView navigationAction:(WKNavigationAction*)action didBecomeDownload:(WKDownload*)download { download.delegate=self; }
-(void)webView:(WKWebView*)webView navigationResponse:(WKNavigationResponse*)response didBecomeDownload:(WKDownload*)download { download.delegate=self; }
-(void)download:(WKDownload*)download decideDestinationUsingResponse:(NSURLResponse*)response suggestedFilename:(NSString*)filename completionHandler:(void(^)(NSURL*))handler {
    NSSavePanel *panel=[NSSavePanel savePanel];
    panel.nameFieldStringValue=filename.lastPathComponent;
    [panel beginSheetModalForWindow:self.window completionHandler:^(NSModalResponse result){
        if(result!=NSModalResponseOK||!panel.URL){handler(nil);return;}
        NSURL *temp=[[NSURL fileURLWithPath:NSTemporaryDirectory()] URLByAppendingPathComponent:NSUUID.UUID.UUIDString];
        [self.downloads setObject:@[temp,panel.URL] forKey:download];handler(temp);
    }];
}
-(void)downloadDidFinish:(WKDownload*)download {
    NSArray *files=[self.downloads objectForKey:download];if(!files)return;
    NSURL *temp=files.firstObject,*dest=files.lastObject;
    NSError *error=nil;
    NSData *data=[NSData dataWithContentsOfURL:temp options:NSDataReadingMappedIfSafe error:&error];
    if(!data||![data writeToURL:dest options:NSDataWritingAtomic error:&error])issue(error.localizedDescription);
    [[NSFileManager defaultManager] removeItemAtURL:temp error:NULL];
    [self.downloads removeObjectForKey:download];
}
-(void)download:(WKDownload*)download didFailWithError:(NSError*)error resumeData:(NSData*)resume {
    NSArray *files=[self.downloads objectForKey:download];
    if(files)[[NSFileManager defaultManager] removeItemAtURL:files.firstObject error:NULL];
    [self.downloads removeObjectForKey:download];
    if(error.code!=NSURLErrorCancelled)issue(error.localizedDescription);
}
@end

void ariadne_open_complete(const char *error) {
    @autoreleasepool {
        NSString *msg=[NSString stringWithUTF8String:error];
        dispatch_async(dispatch_get_main_queue(),^{ if(msg.length)issue(msg); else [owner send:@"reload-state"]; });
    }
}
void ariadne_server_finished(const char *error) {
    @autoreleasepool {
        NSString *msg=[NSString stringWithUTF8String:error];
        dispatch_async(dispatch_get_main_queue(),^{owner.finished=YES;if(msg.length)issue(msg);[NSApp terminate:nil];});
    }
}
void ariadne_cocoa(const char *url) {
    @autoreleasepool {
        [NSApplication sharedApplication];
        [NSApp setActivationPolicy:NSApplicationActivationPolicyRegular];
        owner=[Studio new];owner.url=[NSURL URLWithString:[NSString stringWithUTF8String:url]];
        NSApp.delegate=owner;
        [NSApp run];
    }
}
