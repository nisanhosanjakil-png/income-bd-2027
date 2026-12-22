REFER EARN BD — ইনস্টল ও টেলিগ্রাম মেসেজ চালু করার গাইড

১) config.php খুলে বট টোকেন, চ্যানেল (@সহ), site_url (https://, শেষে / ছাড়া) বসান।
২) সব ফাইল public_html এ আপলোড করুন। ডাটাবেস নিজে বনে যাবে (data ফোল্ডার রাইটেবল)।
৩) হোস্ট টেলিগ্রাম কানেক্ট করতে পারে কিনা tgtest.php দিয়ে দেখুন (✅ আসতে হবে)। ❌ হলে মেসেজ/চ্যানেল-চেক কখনো কাজ করবে না — হোস্ট বদলাতে হবে।
৪) BotFather → /mybots → বট → Bot Settings → Configure Mini App → Enable → URL = আপনার সাইট। (রেফার লিংক এটার উপর চলে)
৫) মেনু বাটন (ব্রাউজারে খুলুন, TOKEN/DOMAIN বদলান):
   https://api.telegram.org/botTOKEN/setChatMenuButton?menu_button={"type":"web_app","text":"অ্যাপ ওপেন","web_app":{"url":"https://DOMAIN/"}}
৬) ওয়েলকাম মেসেজের ওয়েবহুক (SECRET = config.php এর webhook_secret):
   https://api.telegram.org/botTOKEN/setWebhook?url=https://DOMAIN/bot/webhook.php&secret_token=SECRET
   ঠিক হলে {"ok":true} আসবে। getWebhookInfo লিংকে last_error_message দেখে সমস্যা বোঝা যায়:
   https://api.telegram.org/botTOKEN/getWebhookInfo
৭) বটকে চ্যানেলের এডমিন করুন। (strict_join আগে থেকেই true — জয়েন না করলে ঢুকতে পারবে না।) tgtest.php শেষে ডিলিট করুন।
৮) বটে অ্যাপ ওপেন করুন → প্রোফাইল → "এডমিন প্যানেল" (শুধু আপনার আইডিতে)।
